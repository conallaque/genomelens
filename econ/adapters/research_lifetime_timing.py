# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""BRCA1 lifetime, timing and reproductive research models: eleven adapters, none a headline, none a total.

Layer: L2 economics. Phase 9 family B3b. Each adapter reads one non-production module and shows what it can honestly say for this
genome, in the research section of the economics report (and, for the notes, as a model note). Nothing here is an economic value
of this person, so no row is marked for the main report:

- `lifetime.acmg_sf` (ACMG SF v3.3): list membership of the genes the screen reported, plus the RYR1 and ABCD1 reporting rules
  where they apply. It never states whether a finding is reportable and never repeats or corrects the screen's own ACMG flag.
- `lifetime.discovery_modifiers`: cannot apply to any genome today (no sourced usual-care baseline); a model note that carries the
  direction of each clinical-context effect and the parameters a study would have to supply, never a magnitude.
- `lifetime.dual_run`, `lifetime.pathway_decisions`: counts of this run's economics rows by reconciliation category and by
  comparator and attribution status. No legacy dollar is shown (the legacy figures are ones the author withholds).
- `lifetime.reproductive_state`, `lifetime.shared_cost_registry`: for a CFTR recessive carrier only. The live reproductive decision
  and the direction of residual risk (a run records no reproductive context), and the four CMS test costs beside their
  perspective and beneficiary (a partner and a prospective child, never this person).
- `lifetime.archetype_scorecard`, `lifetime.brca1_mortality_hr`: model notes.
- `lifetime.brca1_decision_problem`, `lifetime.brca1_penetrance`: for a BRCA1 pathogenic or likely pathogenic result. The decision
  question with its eligibility (a male carrier gets the module's own refusal); for a female carrier with an observed age, the
  remaining breast and ovarian cancer risk to age 80 from the pooled penetrance curves (PMID 32676552), with the published interval.
- `lifetime.brca1_states`: cannot apply today (its hazards are synthetic).

`econ.research.value_of_knowing_earlier` is a library: the typed quantity states (`unsupported`, `refused`) the two modules above
speak in. No row here carries a typed lifetime result, so `econ.lifetime.outputs.headline_only` over these rows is empty.
"""
from __future__ import annotations

from collections import Counter
from collections.abc import Mapping, Sequence
from typing import Any

from econ.adapters.facts import RunFacts
from econ.adapters.rows import (
    CHILD,
    COMPUTED,
    CONDITIONAL,
    COST,
    DESCRIBES_MODEL,
    PROBABILITY,
    RESEARCH_CAVEAT,
    STATE,
    Adapter,
    Applicability,
    Budget,
    Detail,
    ResearchRow,
    grade,
    no_value_row,
    price_year,
)

MODULES = (
    "econ.research.acmg_secondary_findings",
    "econ.research.discovery_modifiers",
    "econ.research.dual_run",
    "econ.research.pathway_decisions",
    "econ.research.reproductive_state",
    "econ.research.shared_cost_registry",
    "econ.research.value_of_knowing_earlier",
    "econ.lifetime.archetype_scorecard",
    "econ.lifetime.brca1.decision_problem",
    "econ.lifetime.brca1.mortality_hr_audit",
    "econ.lifetime.brca1.penetrance",
    "econ.lifetime.brca1.states",
)
CFTR_BENEFIT = "benefit:reproductive:cftr_partner_screening"
#: American spellings of the words the modules' own prose uses the British way
_US = (("counselling", "counseling"), ("licence", "license"), ("hospitalisation", "hospitalization"), ("behaviour", "behavior"),
       ("programme", "program"), ("organis", "organiz"), ("recognis", "recogniz"), ("minimis", "minimiz"), ("summaris", "summariz"))


def _us(text: Any) -> str:
    out = str(text or "")
    for a, b in _US:
        out = out.replace(a, b).replace(a.capitalize(), b.capitalize())
    return out


def _words(identifier: str) -> str:
    return identifier.replace("_", " ")


# -- what the run reported -------------------------------------------------------------------------------------------------

def _findings(facts: RunFacts) -> list[Mapping[str, Any]]:
    return [f for f in facts.clinical_findings if isinstance(f, Mapping) and f.get("gene")]


def _sex(facts: RunFacts) -> str | None:
    """"female" or "male" only when the run's sex inference is exactly that (it can also be a sentence saying it is not known)."""
    s = str(facts.sex or "").strip().lower()
    return s if s in ("female", "male") else None


def _genes(facts: RunFacts) -> list[str]:
    return sorted({str(f["gene"]).upper() for f in _findings(facts)})


def _note(key: str, source: str, label: str, reason: str, modules: Sequence[str], genes: Sequence[str] = ()) -> ResearchRow:
    return no_value_row(adapter=key, source_module=source, model_key=key.replace(".", ":", 1), label=label, status=DESCRIBES_MODEL,
                        reason=_us(reason), modules=modules, modules_used=modules, genes=genes)


def _state_row(key: str, source: str, label: str, display: str, caveat: str, modules: Sequence[str], *, genes: Sequence[str] = (),
               basis: str = "", sources: Sequence[str] = (), details: Sequence[Detail] = ()) -> ResearchRow:
    """A row that states a state, a decision or a direction: no value, so no dollar and no total, and never the main report."""
    g = grade(key)
    return ResearchRow(
        adapter=key, source_module=source, model_key=key.replace(".", ":", 1), label=label, genes=tuple(genes), quantity=STATE,
        status=CONDITIONAL, caveat=_us(f"{RESEARCH_CAVEAT} {caveat}"), basis=_us(basis), sources=tuple(sources),
        model_grade=g["line"], model_grade_level=g["level"], main_report=False, modules=tuple(modules), modules_used=tuple(modules),
        details=tuple(Detail(d.label, _us(d.text), d.figures) for d in details), display=(("value", _us(display)),))


def _always(_facts: RunFacts) -> Applicability:
    return Applicability(True)


# -- R2: ACMG secondary findings list ----------------------------------------------------------------------------------------

ACMG_KEY = "lifetime.acmg_sf"
ACMG_SOURCE = "econ.research.acmg_secondary_findings"
ACMG_MODULES = (ACMG_SOURCE,)


def _acmg_line(gene: str, findings: Sequence[Mapping[str, Any]], sex: str | None) -> str:
    zyg = {str(f.get("zygosity") or "") for f in findings if str(f["gene"]).upper() == gene}
    line = f"{gene} is one of the genes on the ACMG SF v3.3 list."
    if gene == "RYR1":
        line += (" The list limits RYR1 reporting to variants associated with malignant hyperthermia susceptibility, not the "
                 "congenital myopathy.")
    if gene == "ABCD1":
        line += (" Under the list, a single heterozygous ABCD1 variant is not reported; the reportable genotypes are hemizygous, "
                 "homozygous, or two heterozygous pathogenic or likely pathogenic variants.")
        if "heterozygous" in zyg and sex == "female":
            line += " A heterozygous result in a female falls under that rule."
    return line


def _acmg_compute(facts: RunFacts, _budget: Budget) -> list[ResearchRow]:
    from econ.research import acmg_secondary_findings as A
    rows = [_note(ACMG_KEY, ACMG_SOURCE, "ACMG secondary findings list, version 3.3",
                  f"The ACMG secondary findings list, version {A.VERSION}, names {A.GENE_COUNT_V33} genes; the previous version "
                  f"named {A.GENE_COUNT_V32}, and {', '.join(sorted(A.ADDED_IN_V33))} were added with none removed. This note "
                  "shows gene-list membership only. It does not decide whether any result should be reported as a secondary finding, "
                  "and it does not change the screen's own reading of a result. A variant also needs a pathogenic or likely "
                  "pathogenic classification and the gene's own reporting rule (a recessive gene needs two variants; variants "
                  "of uncertain significance are never reported). Two rules the list carries in force: RYR1 is reported only "
                  "for malignant hyperthermia susceptibility variants, and a single heterozygous ABCD1 variant is not reported. "
                  f"Citation: {A.CITATION}", ACMG_MODULES)]
    findings, sex = _findings(facts), _sex(facts)
    listed = [g for g in _genes(facts) if A.is_on_current_list(g)]
    if listed:
        rows.append(_state_row(
            ACMG_KEY + ".person", ACMG_SOURCE, "Genes reported for this genome that are on the ACMG SF v3.3 list",
            ", ".join(listed) + (" is" if len(listed) == 1 else " are") + " on the list",
            "Gene-list membership only: it is not a statement that a finding is reportable or clinically actionable, and the "
            "screen's own reading of each result stands.", ACMG_MODULES, genes=listed, sources=(f"PMID {A.PMID}",),
            details=[Detail("List membership", _acmg_line(g, findings, sex)) for g in listed]))
    return rows


# -- R7: discovery modifiers (cannot apply today) ----------------------------------------------------------------------------

DM_KEY = "lifetime.discovery_modifiers"
DM_MODULES = ("econ.research.discovery_modifiers", "econ.research.value_of_knowing_earlier")
_CONDITION = "the condition"


def _hypothetical_contexts() -> list[Any]:
    """The recorded-context cases the module speaks to, as typed contexts. They illustrate the model; none is this person's."""
    from core.clinical_state_context import (
        ClinicalStateContext,
        Diagnosis,
        DiagnosisStatus,
        FamilyHistory,
        FamilyHistoryEntry,
        Relation,
    )
    from core.use_context import Tristate
    ctxs: list[Any] = [ClinicalStateContext(diagnoses=(Diagnosis(_CONDITION, status=s),))
                       for s in (DiagnosisStatus.SUSPECTED, DiagnosisStatus.RESOLVED, DiagnosisStatus.RULED_OUT)]
    pedigree = (FamilyHistoryEntry(_CONDITION, Relation.MOTHER, 62.0), FamilyHistoryEntry(_CONDITION, Relation.SIBLING, 55.0))
    ctxs.append(ClinicalStateContext(family_history=FamilyHistory(entries=pedigree, history_taken=Tristate.YES)))
    return ctxs


def _direction_lines() -> tuple[list[str], list[str]]:
    """(direction sentences, missing parameters) from the module's own modifiers: direction only, never a magnitude."""
    from econ.research import discovery_modifiers as D
    from econ.research.value_of_knowing_earlier import unsupported
    magnitude = unsupported("no sourced usual-care discovery baseline or effect size exists").status
    groups: dict[tuple[str, str], list[Any]] = {}
    missing: set[str] = set()
    for ctx in _hypothetical_contexts():
        for m in D.context_modifiers(ctx, _CONDITION):
            if m.quantification is D.Quantification.UNQUANTIFIED:
                tag = m.modifier_id.split(".")
                groups.setdefault((tag[0], tag[1]), []).append(m)
                missing.add(_words(m.missing_parameter))
    lines: list[str] = []
    for (kind, status), mods in sorted(groups.items()):
        who = {"fh": "A recorded family history", "dx": "A recorded diagnosis status"}.get(kind, "A recorded clinical fact")
        effects = sorted({m.effect_on_genomic_discovery_value.value for m in mods if m.target in D.DISCOVERY_TARGETS})
        lines.append(f"{who} ({_words(status)}): " + "; ".join(sorted({m.direction.describes(m.target) for m in mods}))
                     + f"; effect on genomic discovery value: {' or '.join(effects)}; magnitude {magnitude}.")
    return lines, sorted(missing)


def _dm_applies(facts: RunFacts) -> Applicability:
    state = facts.clinical_state
    recorded = state is not None and (bool(getattr(state, "diagnoses", ())) or not state.family_history.is_empty)
    lines, missing = _direction_lines()
    own = ("This run's clinical context records a diagnosis or a family history, but no pathway has a sourced discovery baseline, "
           "so none moves a modeled value." if recorded else
           "This run records no diagnosis and no family history, so its own context moves nothing.")
    return Applicability(False, _us(
        "No pathway has a sourced usual-care discovery baseline (how soon and how often ordinary care would find the condition), so "
        "no discovery value is computed and the benchmark's synthetic baselines are never used. " + own + " Direction only, as the "
        "model states it: " + " ".join(lines) + " Parameters a study would have to supply: " + "; ".join(missing) + "."), "model")


def _no_rows(_facts: RunFacts, _budget: Budget) -> list[ResearchRow]:
    return []


# -- R8: dual run reconciliation ---------------------------------------------------------------------------------------------

DUAL_KEY = "lifetime.dual_run"
DUAL_SOURCE = "econ.research.dual_run"
DUAL_MODULES = (DUAL_SOURCE,)


def _dual_compute(facts: RunFacts, _budget: Budget) -> list[ResearchRow]:
    from econ.research import dual_run as D
    rows = [r for r in ((facts.economics_result or {}).get("findings_with_economics") or ()) if isinstance(r, dict)]
    recs = D.reconcile_rows(rows)
    by = Counter(r.category.value for r in recs)
    bugs = by.get(D.Difference.BUG.value, 0)
    if bugs:
        from core.console import log
        log(f"  WARNING: research model {DUAL_KEY}: {bugs} economics row(s) fall in the BUG reconciliation category "
            "(a legacy and qualified difference no other category explains)")
    if not recs:
        body = "This run has no pharmacogenomic economics rows to reconcile."
    else:
        cats = "; ".join(f"{_words(k)}: {v}" for k, v in sorted(by.items()))
        body = (f"{len(recs)} pharmacogenomic economics rows were reconciled between the legacy and the qualified path. By "
                f"category (counts only): {cats}. Of these categories only legacy over attribution and bug are defects"
                + (f"; {bugs} row(s) are in the bug category and are written to the run log." if bugs else "; none is in the "
                   "bug category."))
    return [_note(DUAL_KEY, DUAL_SOURCE, "Legacy and qualified economics, reconciled by category",
                  body + " No legacy dollar is shown: the legacy figures are ones the engine deliberately withholds. The counts "
                  "describe how this run's rows were classed, not the person.", DUAL_MODULES)]


# -- R15: pathway decisions --------------------------------------------------------------------------------------------------

PD_KEY = "lifetime.pathway_decisions"
PD_SOURCE = "econ.research.pathway_decisions"
PD_MODULES = (PD_SOURCE,)


def _qualified_results(facts: RunFacts) -> Sequence[Any]:
    """This run's canonical qualified economics rows, collected from the surfaces a research model can see (a run's full
    value-of-information record is not part of the facts, so the pooled and information rows may differ from the payload's)."""
    from econ.qualification.qualified_surface import collect
    voi = {"modeled_total": dict(facts.modeled_total), "cascade_value": facts.cascade} if facts.modeled_total else None
    return collect(economics_result=facts.economics_result, voi_result=voi, substitution_econ=facts.substitution_econ,
                   reproductive_econ=facts.reproductive_econ, personal_econ=facts.personal_econ).results


def _pd_compute(facts: RunFacts, _budget: Budget) -> list[ResearchRow]:
    from econ.research import pathway_decisions as P
    rec = P.reconcile(_qualified_results(facts))
    cross = Counter((r.comparator.value, r.attribution) for r in rec["rows"])
    table = "; ".join(f"comparator {_words(c.lower())} with attribution {_words(a.lower())}: {n}"
                      for (c, a), n in sorted(cross.items()))
    body = (f"{rec['total']} economics rows were each given a decided comparator and attribution status (a row with an "
            f"unestablished comparator and a stated reason is decided). By comparator and attribution (counts only): "
            f"{table or 'no rows'}. All comparators decided: {'yes' if rec['all_comparators_decided'] else 'no'}. Rows are counted "
            "from the surfaces a research model can see, so the total can differ from the qualified economics in the payload.")
    return [_note(PD_KEY, PD_SOURCE, "Comparator and attribution status of this run's economics rows", body, PD_MODULES)]


# -- R29 and R30: the CFTR reproductive state and its test costs -------------------------------------------------------------

RS_KEY = "lifetime.reproductive_state"
RS_SOURCE = "econ.research.reproductive_state"
RS_MODULES = (RS_SOURCE, "econ.research.value_of_knowing_earlier")
CO_KEY = "lifetime.shared_cost_registry"
CO_SOURCE = "econ.research.shared_cost_registry"
CO_MODULES = (CO_SOURCE,)


def _cftr_gate(facts: RunFacts) -> str:
    """"" when the genome has a CFTR recessive-carrier result, else the reason it has none."""
    cr = facts.carrier or {}
    carriers = [r for r in cr.get("carriers") or () if isinstance(r, Mapping) and r.get("gene") == "CFTR"]
    other = [r for r in cr.get("affected") or () if isinstance(r, Mapping) and r.get("gene") == "CFTR"]
    if carriers and all(str(r.get("clinical_state") or "recessive_carrier") == "recessive_carrier" for r in carriers):
        return ""
    cv = [f for f in _findings(facts) if str(f["gene"]).upper() == "CFTR" and f.get("category") == "carrier"]
    if cv and not (carriers or other):
        return ""
    if not (carriers or other):
        return "this genome has no CFTR recessive-carrier result, so the reproductive carrier decision does not arise"
    states = sorted({str(r.get("clinical_state") or "affected") for r in carriers + other
                     if str(r.get("clinical_state") or "affected") != "recessive_carrier"} or {"affected"})
    return ("a CFTR result is present but it is not a recessive-carrier state (the screen reads it as "
            f"{', '.join(_words(s) for s in states)}), so the reproductive carrier decision for a carrier does not apply")


def _rs_applies(facts: RunFacts) -> Applicability:
    why = _cftr_gate(facts)
    return Applicability(False, why) if why else Applicability(True)


def _rs_compute(facts: RunFacts, _budget: Budget) -> list[ResearchRow]:
    from econ.research import reproductive_state as R
    res = R.resolve_reproductive_state(R.CFTR_REPRODUCTIVE_SPEC, facts.clinical_state, carrier_finding_present=True)
    rr = res.residual_risk
    recorded = res.state is not R.ReproductiveDecisionState.FUTURE_CONDITIONAL
    ctx = ("This run records no reproductive context (planning and partner testing are not recorded), and a missing record is "
           "not a negative one." if not recorded else "The run's reproductive context was read as recorded.")
    details = [Detail("Why", f"{res.reason}."), Detail("Usual care", res.usual_care_comparator),
               Detail("Residual risk of an affected child", f"direction {_words(rr.direction.value)}. {rr.statement}"),
               Detail("Value", "no dollar, QALY or life-year value is computed for this decision: the pathway's value is refused "
                               "or unsupported in the model, and it would accrue to a prospective child, not to this person.")]
    details += [Detail("Context to settle", f) for f in res.findings]
    return [_state_row(
        RS_KEY, RS_SOURCE, "CFTR carrier: the reproductive decision that is live today",
        f"Decision on the table: {_words(res.decision.value)}. Standing: {_words(res.value.standing.value)}. Residual risk: "
        f"{_words(rr.direction.value)}",
        f"{ctx} It states a decision and a direction, not a value, and the beneficiary is a partner and a prospective child, "
        "never this person; nothing here is added to any total.", RS_MODULES, genes=("CFTR",), details=details,
        basis=f"benefit {CFTR_BENEFIT}; beneficiary {res.value.beneficiary.replace('_', ' ')}")]


def _cost_row(item: Any) -> ResearchRow:
    g = grade(f"{CO_KEY}.{item.cost_id}")
    value = float(item.value)
    caveat = ("A cost of one test, not a value of anything. A federal fee schedule rate (an administered rate, used as stated, never "
              "restated), not what a partner or an insurer pays. The engine's own reproductive rows price this same test from the "
              "prior year's schedule, restated to the price year, so the two figures can differ.")
    details = [Detail("Test", f"{_us(item.resource)} ({item.unit})"), Detail("Clinical use", _us(item.clinical_event)),
               Detail("Source", str(item.source)), Detail("Uncertainty", _us(item.uncertainty)),
               Detail("Beneficiary", "a partner being tested and a prospective child; not this person's own economic value")]
    return ResearchRow(
        adapter=CO_KEY, source_module=CO_SOURCE, model_key=f"lifetime:shared_cost:{item.cost_id}",
        label=f"Partner carrier test cost, {_us(item.resource)}", genes=("CFTR",), quantity=COST, status=COMPUTED, value=value,
        units=f"US dollars {item.unit}", price_year=item.price_year, perspective=CHILD, caveat=caveat,
        basis="Medicare administered rate (CMS clinical laboratory fee schedule); beneficiary: a partner and a prospective child",
        sources=(str(item.source),), model_grade=g["line"], model_grade_level=g["level"], main_report=False,
        modules=CO_MODULES, modules_used=CO_MODULES, details=tuple(details),
        display=(("value", f"${value:,.2f} {item.unit}"),), figures=(value,))


def _co_compute(_facts: RunFacts, _budget: Budget) -> list[ResearchRow]:
    from econ.research import shared_cost_registry as S
    out: list[ResearchRow] = []
    for item in S.costs_for(CFTR_BENEFIT):
        if item.price_year != price_year():
            out.append(_note(CO_KEY, CO_SOURCE, f"Partner carrier test cost, {_us(item.resource)}",
                             f"No dollar is shown: this administered rate is for {item.price_year}, not the {price_year()} price "
                             "year, and an administered rate has no history to restate it to.", CO_MODULES, ("CFTR",)))
        else:
            out.append(_cost_row(item))
    return out


# -- T1, T3: model notes -----------------------------------------------------------------------------------------------------

AS_KEY = "lifetime.archetype_scorecard"
AS_SOURCE = "econ.lifetime.archetype_scorecard"
AS_MODULES = (AS_SOURCE,)
HR_KEY = "lifetime.brca1_mortality_hr"
HR_SOURCE = "econ.lifetime.brca1.mortality_hr_audit"
HR_MODULES = (HR_SOURCE,)


def _as_compute(_facts: RunFacts, _budget: Budget) -> list[ResearchRow]:
    from econ.lifetime import archetype_scorecard as A
    picks = "; ".join(f"{c.label} ({c.expected_model_type.lower()})" for c in A.selected())
    return [_note(AS_KEY, AS_SOURCE, "The three pathways chosen to test the lifetime architecture",
                  f"Of {len(A.CANDIDATES)} candidate pathways, three were chosen to stress different structures and force different "
                  f"kinds of answer, including refusals, not because they are the most valuable: {picks}. Scores are ordinal on "
                  "purpose, so a strong score in one area cannot make up for an absent one in another. This describes how the "
                  "lifetime models were chosen, not this genome.", AS_MODULES)]


def _hr_compute(facts: RunFacts, _budget: Budget) -> list[ResearchRow]:
    from econ.lifetime.brca1 import mortality_hr_audit as H
    a = H.AUDITS["brrm_all_cause_brca1"]
    carrier = "BRCA1" in _genes(facts)
    tail = " A BRCA1 result was reported for this genome, but this note values no surgery decision for it." if carrier else ""
    return [_note(HR_KEY, HR_SOURCE, "BRCA1 mortality hazard ratio: why it is not a model input",
                  f"The published all-cause mortality hazard ratio for risk-reducing mastectomy in BRCA1 carriers (PMID {a.pmid}) "
                  "is not used as an input. About half of its reduction is in causes of death mastectomy cannot touch (ovarian and "
                  "other cancers), which reflects differences in other surgery, birth cohort and who chooses surgery. And it "
                  "compares surgery with intensive surveillance among women who already knew their result, so it says nothing "
                  "about the value of testing. The breast-cancer-specific ratio rests on one death in the surgical group and is "
                  "used only as a directional check." + tail, HR_MODULES, genes=("BRCA1",) if carrier else ())]


# -- T2, T4: BRCA1 decision problem and penetrance ---------------------------------------------------------------------------

DP_KEY = "lifetime.brca1_decision_problem"
DP_SOURCE = "econ.lifetime.brca1.decision_problem"
DP_MODULES = (DP_SOURCE,)
PEN_KEY = "lifetime.brca1_penetrance"
PEN_SOURCE = "econ.lifetime.brca1.penetrance"
PEN_MODULES = (PEN_SOURCE,)
PEN_PMID = "32676552"


def _has_age(facts: RunFacts) -> bool:
    return bool(facts.age_is_observation) and facts.age is not None


def _brca1_gate(facts: RunFacts, *, need_age: bool) -> str:
    """"" when a BRCA1 carrier meets the model's entry rules as far as the run can tell, else why the model does not apply."""
    from econ.lifetime.brca1 import decision_problem as D
    if "BRCA1" not in _genes(facts):
        return "no BRCA1 pathogenic or likely pathogenic variant was reported for this genome"
    sex = _sex(facts)
    if sex is None:
        return "sex is not established for this genome, and this model covers female carriers only"
    try:
        if sex == "male":
            D.Subject(index_age=40, sex=D.Sex.MALE)         # the age is a placeholder; the sex rule refuses first
        if _has_age(facts):
            D.Subject(index_age=int(facts.age or 0), sex=D.Sex.FEMALE)
    except D.EligibilityRefusal as e:
        return f"the model's eligibility rule refuses this carrier: {e}"
    if need_age and not _has_age(facts):
        return ("the person's age is not observed in this run (age is required: remaining risk depends on the age reached), so "
                "no remaining risk is computed")
    return ""


def _dp_applies(facts: RunFacts) -> Applicability:
    why = _brca1_gate(facts, need_age=False)
    return Applicability(False, why) if why else Applicability(True)


def _dp_compute(facts: RunFacts, _budget: Budget) -> list[ResearchRow]:
    elig = ("The model's sex and age entry rules are met" if _has_age(facts) else
            "The model's age entry rule cannot be checked, because the person's age is not observed in this run")
    details = [Detail("Eligibility", f"{elig}. The model also requires a carrier with no breast or ovarian cancer to date and no "
                                     "risk-reducing surgery, which a run does not record, so it is not confirmed."),
               Detail("Comparator", "the same woman under usual care, including the real chance that her carrier status is found "
                                    "later by an ordinary route (family history, a relative's test, her own diagnosis); never "
                                    "'status never known'."),
               Detail("Mortality", "enters through lower cancer incidence and cancer survival, not through an all-cause hazard "
                                   "ratio (see the mortality note).")]
    return [_state_row(
        DP_KEY, DP_SOURCE, "BRCA1 carrier: the decision problem the lifetime model asks",
        "Question stated, eligibility as noted; no value computed",
        "A statement of the question and who it covers, not an answer: this run computes no value for it. It asks about the "
        "timing of information in a carrier, not about having the variant.",
        DP_MODULES, genes=("BRCA1",), details=details,
        basis="For a woman who carries a BRCA1 pathogenic variant: what changes because that status is known now and acted on, "
              "against what would otherwise have happened to the same woman")]


def _pen_applies(facts: RunFacts) -> Applicability:
    why = _brca1_gate(facts, need_age=True)
    if not why and int(facts.age or 0) >= 80:
        why = "the person is at or past age 80, the horizon of the published penetrance curves"
    return Applicability(False, why) if why else Applicability(True)


def _risk_row(curve: Any, age: int, name: str) -> ResearchRow:
    top = curve.points[-1]                       # age 80, the anchor the interval comes from
    point = curve.conditional_remaining_risk(age, top.age)
    f_a = curve.cumulative_to(age)
    lo, hi = (top.ci_low - f_a) / (1.0 - f_a), (top.ci_high - f_a) / (1.0 - f_a)
    interval = 0.0 < lo <= point <= hi
    p100, lo100, hi100 = round(point * 100, 1), round(lo * 100, 1), round(hi * 100, 1)
    g = grade(PEN_KEY)
    shown = f"{p100}% chance of {name} cancer between age {age} and 80" + (f" (range {lo100}% to {hi100}%)" if interval else "")
    kind = ("published 95% interval of the cumulative risk to age 80, carried through the conditioning on the point estimate "
            "at the current age; not a confidence interval for the conditional risk" if interval else
            "no interval shown: the published interval to age 80 reaches below the risk already passed at this age")
    caveat = (f"Population-derived estimate for BRCA1 carriers (pooled studies, PMID {PEN_PMID}), not a personal prediction. It "
              "assumes no breast or ovarian cancer to date and no risk-reducing surgery, neither of which this run records, and "
              "it is likely too high because the largest contributing cohort was recruited through family clinics. "
              "Confirm with a genetic counselor.")
    return ResearchRow(
        adapter=PEN_KEY, source_module=PEN_SOURCE, model_key=f"lifetime:brca1_penetrance:{name}", genes=("BRCA1",),
        label=f"BRCA1 carrier: remaining {name} cancer risk to age 80", quantity=PROBABILITY, status=CONDITIONAL,
        value=round(point, 4), units=f"chance between age {age} and 80, given no {name} cancer by age {age}",
        low=round(lo, 4) if interval else None, high=round(hi, 4) if interval else None, interval_kind=kind, caveat=caveat,
        basis=f"remaining risk = (F(80) - F({age})) / (1 - F({age})) from the published cumulative curve, which is "
              f"{curve.surgery_handling.value.replace('_', ' ').lower()}", sources=(f"PMID {PEN_PMID}",),
        model_grade=g["line"], model_grade_level=g["level"], main_report=False, modules=PEN_MODULES, modules_used=PEN_MODULES,
        display=(("value", shown),), figures=(p100, lo100, hi100) if interval else (p100,))


def _pen_compute(facts: RunFacts, _budget: Budget) -> list[ResearchRow]:
    from econ.lifetime.brca1 import penetrance as P
    age = int(facts.age or 0)
    return [_risk_row(P.CURVES[k], age, k) for k in ("breast", "ovarian")]


# -- T5: states (cannot apply today) -----------------------------------------------------------------------------------------

ST_KEY = "lifetime.brca1_states"
ST_MODULES = ("econ.lifetime.brca1.states",)


def _st_applies(_facts: RunFacts) -> Applicability:
    from econ.lifetime.brca1 import states as S
    S.check_occupancy(S.initial_occupancy(), 0)
    return Applicability(False, (
        f"The BRCA1 cohort state model ({len(S.BRCA1State)} states, death absorbing, competing risks composed as rates rather than "
        "added probabilities, occupancy checked every cycle) cannot run for any genome today: the only hazards available to it "
        "are synthetic test values, and a synthetic hazard is never shown as a person's. The starting cohort conserves "
        "occupancy."), "model")


ADAPTERS = (
    Adapter(key=ACMG_KEY, tier="research", title="ACMG secondary findings list (v3.3)", modules=ACMG_MODULES,
            applies=_always, compute=_acmg_compute),
    Adapter(key=DM_KEY, tier="research", title="Clinical-context modifiers of the usual-care counterfactual", modules=DM_MODULES,
            applies=_dm_applies, compute=_no_rows),
    Adapter(key=DUAL_KEY, tier="research", title="Legacy and qualified economics, reconciled by category", modules=DUAL_MODULES,
            applies=_always, compute=_dual_compute),
    Adapter(key=PD_KEY, tier="research", title="Comparator and attribution status of the economics rows", modules=PD_MODULES,
            applies=_always, compute=_pd_compute),
    Adapter(key=RS_KEY, tier="research", title="CFTR carrier: the live reproductive decision", modules=RS_MODULES,
            applies=_rs_applies, compute=_rs_compute),
    Adapter(key=CO_KEY, tier="research", title="CFTR partner carrier test costs", modules=CO_MODULES, applies=_rs_applies,
            compute=_co_compute),
    Adapter(key=AS_KEY, tier="research", title="Which pathways test the lifetime architecture", modules=AS_MODULES,
            applies=_always, compute=_as_compute),
    Adapter(key=DP_KEY, tier="research", title="BRCA1 decision problem", modules=DP_MODULES, applies=_dp_applies,
            compute=_dp_compute),
    Adapter(key=HR_KEY, tier="research", title="BRCA1 mortality hazard ratio audit", modules=HR_MODULES, applies=_always,
            compute=_hr_compute),
    Adapter(key=PEN_KEY, tier="research", title="BRCA1 remaining cancer risk to age 80", modules=PEN_MODULES,
            applies=_pen_applies, compute=_pen_compute),
    Adapter(key=ST_KEY, tier="research", title="BRCA1 cohort state model", modules=ST_MODULES, applies=_st_applies,
            compute=_no_rows),
)
