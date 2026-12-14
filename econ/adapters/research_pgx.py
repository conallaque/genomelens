# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The pharmacogenomic research models, for a genome with an actionable PGx result (Phase 9, batch B1).

Layer: L2 economics. Seventeen adapters over the thirteen PGx research modules, the life-course exposure tree and the CYP2C19 part of
the PSA module. A pathway applies when this run's PGx result lists an actionable finding for one of its drugs at a phenotype the
pathway names (so the clopidogrel pathway needs a CYP2C19 poor or intermediate metabolizer), or when the modeled total carries the
engine's own decision for it (production's reading of a DPYD result, for example). Each adapter imports its modules when it runs.

WHAT EACH ROW IS.
- Re-pricings (conditional decision model, model selection, linked-evidence chain, replacement testing, value ledger, the
  medication context's live payoff, the CYP2C19 sensitivity) are second models of decisions the engine already prices. Each applies
  only when the run carries that production decision, sets `alternative_to` to its key, stays in the economics report and never
  repeats the production row's value.
- Population values: a per-patient-tested result (the Veterans antiplatelet strategy) and an expected value weighted by a
  population-average trigger probability (US adults) carry the POPULATION perspective and a badge in their own text, and never reach
  the main report.
- Probabilities, brackets, frequencies and states stay in the research section. The exposure bracket is never multiplied into a
  value; the exposure tree bounds the chance of any exposure (Frechet) and never adds probabilities.
- Model notes: the evidence searches (PMIDs only), each pathway's outcome completeness, and the Veterans antiplatelet model, which
  applies only after an acute coronary syndrome or PCI, a history no run records.

LICENSING (project decision 8, open). No guideline or CPIC text is quoted: the trigger rows read the counterfactuals' flags and rates,
never their quotations, and the frequency rows carry the source's "License NOT VERIFIED" in their caveat. MEDICATIONS: only the
run's stated current drugs are read (as active); the medication-context module's synthetic cases and synthetic genotype are never
shown. Nothing here enters a total, a headline or the main report's block.
"""
from __future__ import annotations

import dataclasses
import re
from collections.abc import Callable, Iterable, Mapping, Sequence
from typing import Any, NamedTuple

from econ.adapters.facts import RunFacts
from econ.adapters.rows import (
    CONDITIONAL,
    COST,
    DESCRIBES_MODEL,
    FREQUENCY,
    NMB,
    NOT_APPLICABLE,
    NOT_COMPUTED,
    PAYER,
    POPULATION,
    PROBABILITY,
    RESEARCH_CAVEAT,
    STATE,
    USD_QUANTITIES,
    Adapter,
    Applicability,
    Budget,
    Detail,
    ResearchRow,
    exact_usd_text,
    grade,
    no_value_row,
    price_year,
    restate_usd,
    usd_text,
)
from econ.research.drug_action_econ import GENERIC_ACTION, POINTER

#: every econ module this family calls (`tests/structure/test_econ_reach_coverage.py` reads the adapters' own lists)
MODULES = (
    "econ.research.blocked_pathway_research",
    "econ.research.conditional_pgx_model",
    "econ.research.drug_action_econ",
    "econ.research.exposure_reconstruction",
    "econ.research.linked_evidence",
    "econ.research.multi_outcome",
    "econ.research.pathway_model_selection",
    "econ.research.pgx_medication_context",
    "econ.research.pgx_triggers",
    "econ.research.phenotype_frequency",
    "econ.research.replacement_testing",
    "econ.research.value_ledger",
    "econ.research.vha_antiplatelet_model",
    "econ.research.psa",
    "econ.lifecourse.exposure_tree",
    "econ.audit.attribution_model",
    "econ.audit.frontier_ledger",
)
_TRIG = "econ.research.pgx_triggers"
_POP_AVG = "POPULATION AVERAGE:"
_POP_TEST = "POPULATION TESTING STRATEGY:"
_SECTION_B = "its row is in section B of the economics"


# ── the pathways, and which of them this genome reaches ────────────────────────────────────────────────────────────────────

class _Spec(NamedTuple):
    genes: tuple[str, ...]
    words: tuple[str, ...]          # drug words matched against the PGx result's drug labels
    decisions: tuple[str, ...]      # the engine's own decision keys for it, the one a re-pricing names first
    label: str
    codes: tuple[str, ...] = ("PM", "IM")


#: the research modules' pathway keys; "dpyd" stands for the fluoropyrimidine pathway, which most research modules do not cover
_SPECS: dict[str, _Spec] = {
    "clopidogrel": _Spec(("CYP2C19",), ("clopidogrel",), ("clopidogrel", "clopidogrel_stroke"), "clopidogrel"),
    "warfarin_dosing": _Spec(("CYP2C9", "VKORC1"), ("warfarin",), ("warfarin",), "warfarin"),
    "simvastatin_myopathy_avoidance": _Spec(("SLCO1B1",), ("simvastatin",), ("statin_slco1b1",), "simvastatin"),
    "tacrolimus_dosing": _Spec(("CYP3A5",), ("tacrolimus",), ("tacrolimus",), "tacrolimus", ("IM", "NM")),
    "thiopurines_azathioprine_6_mercaptopurine": _Spec(
        ("TPMT", "NUDT15"), ("azathioprine", "mercaptopurine", "thioguanine", "thiopurine"), ("thiopurine",), "thiopurines"),
    "abacavir": _Spec(("HLA-B*57:01",), ("abacavir",), ("abacavir",), "abacavir", ("POS",)),
    "irinotecan_dosing": _Spec(("UGT1A1",), ("irinotecan",), ("irinotecan",), "irinotecan"),
    "codeine_antidepressant_metabolism": _Spec(
        ("CYP2D6",), ("codeine", "tramadol", "paroxetine", "fluoxetine", "venlafaxine"), ("opioid_analgesia",),
        "codeine, tramadol or antidepressants", ("PM", "IM", "UM")),
    "dpyd": _Spec(("DPYD",), ("fluorouracil", "capecitabine"), ("dpyd", "dpyd_breast"), "fluoropyrimidines"),
}
#: the attribution model's pathway for a research pathway (the four with a trigger model and a priced reactive assay)
_ATTRIBUTION = {"clopidogrel": "cyp2c19_clopidogrel", "dpyd": "dpyd_fluoropyrimidine",
                "thiopurines_azathioprine_6_mercaptopurine": "tpmt_nudt15_thiopurine", "abacavir": "hla_b_5701_abacavir"}
#: the trigger module's trigger and counterfactual for each of those four
_TRIGGER = {"clopidogrel": ("trigger:cyp2c19:antiplatelet_decision", "cyp2c19_clopidogrel"),
            "dpyd": ("trigger:dpyd:fluoropyrimidine_exposure", "dpyd_fluoropyrimidine"),
            "abacavir": ("trigger:hla_b_5701:abacavir_exposure", "hla_b_5701_abacavir"),
            "thiopurines_azathioprine_6_mercaptopurine": ("trigger:tpmt_nudt15:thiopurine_exposure", "tpmt_nudt15_thiopurine")}
_REPLACEMENT = {"cyp2c19_clopidogrel": "replace:cyp2c19_assay", "dpyd_fluoropyrimidine": "replace:dpyd_assay",
                "tpmt_nudt15_thiopurine": "replace:tpmt_nudt15_assay", "hla_b_5701_abacavir": "replace:hla_b_5701_typing"}


class _Hit(NamedTuple):
    pathway: str
    label: str
    genes: tuple[str, ...]          # this genome's actionable genes on the pathway (the pathway's genes when only the engine's row says so)
    phenotype: str                  # "CYP2C19 Intermediate Metabolizer (IM)"; "" when only the engine's row says so
    decisions: tuple[str, ...]      # the engine's decisions for it that this run carries
    drugs: tuple[str, ...]          # the actionable drug labels of the PGx result

    @property
    def decision(self) -> str:
        return self.decisions[0] if self.decisions else ""


def _priced(mt: Mapping[str, Any]) -> list[dict]:
    return [r for lst in ("decisions", "conditional", "alternatives", "held_values") for r in (mt or {}).get(lst) or ()
            if isinstance(r, dict)]


def _base(r: Mapping[str, Any]) -> str:
    return str(r.get("decision_base") or r.get("decision") or "").removesuffix("_after_10y")


def _actionable(facts: RunFacts) -> list[Mapping[str, Any]]:
    return [f for f in facts.pgx_actionable if isinstance(f, Mapping) and f.get("gene") and f.get("drug")]


def _code(facts: RunFacts, gene: str) -> str:
    return str(((facts.pgx_per_gene or {}).get(gene) or {}).get("phenotype_code") or "")


def _hits(facts: RunFacts) -> dict[str, _Hit]:
    """research pathway -> what this genome has on it (only the pathways it reaches)."""
    priced = {_base(r) for r in _priced(facts.modeled_total)}
    out = {}
    for key, s in _SPECS.items():
        genes, drugs, phen = [], [], []
        for f in _actionable(facts):
            g, drug = str(f["gene"]), str(f["drug"])
            code = _code(facts, g)
            if g in s.genes and not (code and code not in s.codes) and any(w in drug.lower() for w in s.words):
                genes.append(g)
                drugs.append(drug)
                phen.append(f"{g} {f.get('phenotype') or code}".strip())
        decisions = tuple(d for d in s.decisions if d in priced)
        if drugs or decisions:
            out[key] = _Hit(key, s.label, tuple(dict.fromkeys(genes)) or s.genes, "; ".join(dict.fromkeys(phen)), decisions,
                            tuple(dict.fromkeys(drugs)))
    return out


def _reaches(pathways: Callable[[], Iterable[str]], none: str) -> Callable[[RunFacts], Applicability]:
    """`applies` for an adapter covering `pathways()` (read from its module when it runs)."""
    def applies(facts: RunFacts) -> Applicability:
        keys = set(pathways())
        return Applicability(True) if keys & set(_hits(facts)) else Applicability(False, none)
    return applies


# ── row helpers ──────────────────────────────────────────────────────────────────────────────────────────────────────────

class _A(NamedTuple):
    key: str
    source: str
    modules: tuple[str, ...]


def _figs(*texts: str) -> tuple[float, ...]:
    """Every money, QALY or percentage figure the texts print, as a number (`econ.lifecourse.claims`)."""
    from econ.lifecourse.claims import extract_figures
    out = []
    for f in extract_figures("\n".join(t for t in texts if t)):
        digits = "".join(ch for ch in f["text"] if ch.isdigit() or ch == ".").strip(".")
        if digits:
            v = float(digits)
            out.append(v * 1000 if "thousand" in f["text"] else v * 1_000_000 if "million" in f["text"] else v)
    return tuple(out)


def _texts(label: str, display: Sequence[tuple[str, str]], details: Sequence[Detail], *more: str) -> list[str]:
    return [label, *(t for _, t in display), *(d.text for d in details), *more]


def _value(a: _A, key: str, label: str, quantity: str, *, caveat: str, display: Sequence[tuple[str, str]],
           details: Sequence[Detail] = (), genes: Sequence[str] = (), interval_kind: str = "", basis: str = "",
           **kw: Any) -> ResearchRow:
    """A row with a value: its model grade, price year (dollars), modules and every figure it prints."""
    g = grade(key)
    details = tuple(details)
    return ResearchRow(
        adapter=a.key, source_module=a.source, model_key=key, label=label, quantity=quantity, genes=tuple(genes),
        caveat=caveat, basis=basis, interval_kind=interval_kind, model_grade=g["line"], model_grade_level=g["level"],
        price_year=price_year() if quantity in USD_QUANTITIES else None, modules=a.modules, modules_used=a.modules,
        details=details, display=tuple(display),
        figures=_figs(*_texts(label, display, details, caveat, basis, interval_kind)), **kw)


def _no(a: _A, key: str, label: str, status: str, reason: str, genes: Sequence[str] = (),
        sources: Sequence[str] = ()) -> ResearchRow:
    r = no_value_row(adapter=a.key, source_module=a.source, model_key=key, label=label, status=status, reason=reason,
                     modules=a.modules, modules_used=a.modules, genes=genes)
    return dataclasses.replace(r, sources=tuple(sources)) if sources else r


def _pct(p: float) -> str:
    x = 100.0 * float(p)
    return f"{x:.1f}%" if x < 10 else f"{x:.0f}%"


def _step(lo: float, hi: float) -> int:
    """One display step for both ends of an interval, from its midpoint (as the pediatric rows do)."""
    from econ.lifecourse.status import display_step
    mid = (lo + hi) / 2.0
    return display_step(mid if mid else hi, lo, hi)


def _range(lo: float, hi: float) -> str:
    s = _step(lo, hi)
    a, b = usd_text(lo, s)[0], usd_text(hi, s)[0]
    return a if a == b else f"{a} to {b}"


def _shown(v: float, lo: float, hi: float) -> tuple[tuple[str, str], ...]:
    """The value and, when it reads differently at this precision, the interval (one step for all three figures)."""
    text, rng = usd_text(v, _step(lo, hi))[0], _range(lo, hi)
    return (("value", text),) if rng == text else (("value", text), ("interval", rng))


def _pmids(ids: Iterable[str]) -> list[str]:
    return list(dict.fromkeys(str(x).strip() for x in ids if str(x or "").strip()))


def _pmids_in(text: str) -> tuple[str, ...]:
    return tuple(f"PMID {x}" for x in dict.fromkeys(re.findall(r"PMID[:\s]*(\d{6,9})", str(text or ""))))


def _slug(s: str) -> str:
    return re.sub(r"[^a-z0-9]+", "_", s.lower()).strip("_")


def _not_priced(hit: _Hit) -> str:
    return (f"the engine prices no {hit.label} decision for this genome (where it lists the finding as excluded, its reason is in "
            "the economics report), so this second model has nothing to re-price")


def _current(facts: RunFacts, hit: _Hit) -> bool:
    words = _SPECS[hit.pathway].words
    return any(w in d.lower() for d in facts.current_drugs for w in words)


_GATE_WORDS = {
    "EFFECT_NOT_SIGNIFICANT": "the published effect of genotype-guided care on the modeled event is not statistically significant",
    "EFFECT_WRONG_OUTCOME": "the published effect is on another outcome than the modeled event",
    "EFFECT_NOT_ESTABLISHED": "no effect of genotype-guided care on the modeled event has been established",
    "EFFECT_UNREVIEWED": "no effect evidence has been reviewed for this gene and drug",
}


def _effect_key(gene: str) -> str:
    from econ.research.conditional_pgx_model import _PATHWAY_FOR_GENE
    return _PATHWAY_FOR_GENE.get(gene, "")


def _effect(gene: str) -> tuple[float | None, str]:
    """(the reviewed effect when the effect gate lets a number publish, else None; the gate in words)."""
    from econ.methods.intervention_effect import effective_rrr, gate_for
    key = _effect_key(gene)
    gate = gate_for(key)
    rrr, _denominator = effective_rrr(key)
    if gate.permits_a_published_number and rrr is not None:
        return float(rrr), "a reviewed effect on the modeled event"
    return None, _GATE_WORDS.get(gate.value, gate.value.replace("_", " ").lower())


def _trigger_p(pathway: str) -> tuple[float | None, str]:
    """(the trigger model's probability of facing the decision, its horizon in words), or (None, "")."""
    from econ.research.pgx_triggers import TRIGGERS
    tid = (_TRIGGER.get(pathway) or ("", ""))[0]
    t = TRIGGERS.get(tid)
    if t is None or t.trigger_probability is None:
        return None, ""
    return float(t.trigger_probability), ("a lifetime" if t.time_horizon_years >= 50 else f"{t.time_horizon_years:g} years")


# ── R4 blocked_pathway_research: what the search for the missing evidence returned (model notes, PMIDs only) ──────────────

_R4 = _A("pgx.blocked_pathway_research", "econ.research.blocked_pathway_research", ("econ.research.blocked_pathway_research",))
_OUTCOME = {"NOT_SEARCHED": "not searched", "NOT_FOUND": "searched, and nothing of the qualifying kind was found",
            "FOUND_NON_QUALIFYING": "found, and none of it qualifies", "FOUND_QUALIFYING": "found, and at least one source qualifies"}


def _r4_pathways() -> Iterable[str]:
    from econ.research.blocked_pathway_research import RESEARCH
    return RESEARCH


def _cite(ids: Sequence[str]) -> str:
    return f" (PMID {', '.join(ids)})" if ids else ""


def _r4(facts: RunFacts, _b: Budget) -> list[ResearchRow]:
    from econ.research.blocked_pathway_research import RESEARCH
    out = []
    for key, hit in _hits(facts).items():
        p = RESEARCH.get(key)
        if p is None:
            continue
        eff = _pmids(c.pmid for c in p.effect_citations + p.other_citations)
        econ = _pmids(a.pmid for a in p.economic_arms)
        when = p.effect_protocol.searched_on if p.effect_protocol else "date not recorded"
        reason = (f"what a search for the missing evidence returned (searched {when}): the effect of genotype-guided care, "
                  f"{_OUTCOME[p.effect_outcome.value]}{_cite(eff)}; an economic evaluation matching the decision, "
                  f"{_OUTCOME[p.economic_outcome.value]}{_cite(econ)}. "
                  + ("The pathway stays blocked after the search: a source found is not a gate passed."
                     if p.blocked_after_research else "A gate module records a pass for it."))
        out.append(_no(_R4, f"pgx:evidence_search:{key}", f"{hit.label.capitalize()}: the search for the missing evidence",
                       DESCRIBES_MODEL, reason, hit.genes, tuple(f"PMID {x}" for x in eff + econ)))
    return out


# ── R6 conditional_pgx_model: the two-arm model, value if the drug is prescribed (an alternative) ─────────────────────────

_R6 = _A("pgx.conditional_pgx_model", "econ.research.conditional_pgx_model",
         ("econ.research.conditional_pgx_model", _TRIG))
_COMPONENT_WORDS = {"published rrr": "the published effect", "p_adr": "the event probability", "adr_cost": "the event cost",
                    "qaly": "the QALY loss per event"}


def _r6_pathways() -> Iterable[str]:
    return [k for k, s in _SPECS.items() if s.genes and any(g in _pgx_table() for g in s.genes)]


def _pgx_table() -> Mapping[str, Mapping[str, Any]]:
    from econ.totals.health_economics import PGX_ECONOMICS
    return PGX_ECONOMICS


def _r6(facts: RunFacts, _b: Budget) -> list[ResearchRow]:
    from econ.research.conditional_pgx_model import build
    table = _pgx_table()
    out = []
    for key, hit in _hits(facts).items():
        for gene in (g for g in hit.genes if g in table):
            mk, label = f"pgx:conditional:{_slug(gene)}", f"{gene} and {hit.label}: value if the drug is prescribed"
            if not hit.decision:
                out.append(_no(_R6, mk, label, NOT_APPLICABLE, _not_priced(hit), (gene,)))
                continue
            spec = dict(table[gene])
            p, horizon = _trigger_p(key)
            res = build(gene=gene, drug=str(spec.get("drug") or hit.label), spec=spec, exposure_probability=p,
                        currently_exposed=_current(facts, hit))
            if res.reportable_nmb is None:
                raw = list((res.parameter_provenance or {}).get("missing") or ())
                missing = [_COMPONENT_WORDS.get(m, m) for m in raw]
                why = (f"components absent: {', '.join(missing)}" if missing else "its effect is not supported")
                sc = SCENARIO_RRR.get(gene)
                if sc is not None and set(raw) <= {"published rrr"}:
                    # ESTIMATE, NOT A REFUSAL (RC2): the model on the effect's point estimate, labeled a scenario
                    sres = build(gene=gene, drug=str(spec.get("drug") or hit.label), spec=spec, exposure_probability=p,
                                 currently_exposed=_current(facts, hit), scenario_rrr=sc[0])
                    out.append(_r6_value(hit, gene, mk, label, sres, spec, p, horizon, _current(facts, hit),
                                         scenario=(sc[0], sc[1], f"{why}: {_effect(gene)[1]}")))
                    continue
                out.append(_no(_R6, mk, label, NOT_COMPUTED, f"the model ran and withholds its number ({why}): "
                               f"{_effect(gene)[1]}", (gene,)))
                continue
            out.append(_r6_value(hit, gene, mk, label, res, spec, p, horizon, _current(facts, hit)))
    return out


#: THE EFFECT'S POINT ESTIMATE AS A SCENARIO (RC2, the project's "estimate, don't refuse", 2026-11-29): where the gate withholds the
#: two-arm model's number only because the published effect is not established, the model is run on this stated effect and shown,
#: labeled ESTIMATED with why it is a scenario; never a base case, never counted (the qualified verdict stands)
SCENARIO_RRR: dict[str, tuple[float, str]] = {
    "CYP2C19": (0.34, "TAILOR-PCI (Pereira NL et al., JAMA 2020, PMID 32840598): ischemic composite in loss-of-function carriers HR 0.66 "
                      "(95% CI 0.43-1.02), P=.06, so 1 - 0.66; the point estimate of a non-significant result"),
    "DPYD": (0.466, "Brooks GA et al., Clin Colorectal Cancer 2022 (PMID 35668003), Table 1: severe toxicity 0.73 for DPYD*2A carriers at the "
                    "standard dose (Deenen 2016, historical controls, PMID 26573078) against 0.39 with genotype-guided dosing (Henricks "
                    "2018, PMID 30348537), so 1 - 0.39/0.73; not a randomized comparison"),
    "CYP3A5": (0.0, "no effect of CYP3A5-guided tacrolimus dosing on rejection has been measured: Shuker 2016 (PMID 26714287) and Thervet "
                    "2010 (PMID 20393454) improved time in the target range, not rejection; a zero effect, so the value is the guided "
                    "arm's cost alone"),
    "CYP2D6": (0.6, "the curated row's 0.6, which an audit could not match to a source (CPIC opioids 2021, PMID 33387367, is a dosing "
                    "guideline and estimates no effect of testing); an assumption, shown only as a scenario"),
}


def _r6_value(hit: _Hit, gene: str, mk: str, label: str, res: Any, spec: Mapping[str, Any], p: float | None, horizon: str,
              current: bool, scenario: tuple[float, str, str] | None = None) -> ResearchRow:
    text, _ = usd_text(float(res.nmb))
    expected = ("not formed: no sourced probability that the drug is ever prescribed (the trigger model leaves it unsourced), "
                "and a population prescription share is not used as one" if res.expected_value is None or p is None else
                f"{usd_text(float(res.expected_value))[0]} if weighted by the trigger model's population-average probability of "
                f"facing the decision, {_pct(p)} over {horizon}; a population rate, not a forecast for this person")
    details = (Detail("Expected value", expected),
               Detail("Realized now", "the drug is a stated current drug, so the value if prescribed is live" if current else
                      "none: the drug is not among the run's stated current drugs, a true modeled zero"),
               Detail("Effect", f"{_effect(gene)[1]}, from the engine's effect registry"),
               Detail("Denominator", "per identified carrier who receives the drug; published trial economics are usually per "
                                     "patient tested, which differs by about the reciprocal of the carrier share"))
    if scenario is not None:
        details = (Detail("Effect", f"ESTIMATED, A SCENARIO: relative reduction {scenario[0]:g}, {scenario[1]}. The base case is withheld "
                                    f"({scenario[2]})"), *details[:2], details[3])
    caveat = (("ESTIMATED: the model on a scenario effect, not a published effect that passed the evidence gate. " if scenario else "")
              + f"Conditional on the drug being prescribed: the value to an identified carrier who takes it, not an expected value and "
              f"not a forecast for this person. A second model of the engine's own {hit.label} decision ({_SECTION_B}), shown as "
              "an alternative and never counted. Its test cost is the model's round figure, which carries no price year; its event "
              "cost is in the price year's dollars.")
    return _value(_R6, mk, label, NMB, status=CONDITIONAL, value=float(res.nmb), genes=(gene,), perspective=PAYER,
                  units="USD per identified carrier who receives the drug", alternative_to=hit.decision, caveat=caveat,
                  sources=_pmids_in(spec.get("src") or ""), details=details,
                  basis=f"two arms, usual care against genotype-guided care, conditional on {hit.label} being prescribed",
                  display=(("caption", "value if the drug is prescribed, per identified carrier"), ("value", text)))


# ── R9 exposure_reconstruction: lifetime exposure bracketed from annual evidence (never multiplied into a value) ──────────

_R9 = _A("pgx.exposure_reconstruction", "econ.research.exposure_reconstruction", ("econ.research.exposure_reconstruction",))


def _r9_pathways() -> Iterable[str]:
    from econ.research import exposure_reconstruction as er
    return [*er.RECONSTRUCTED, *er.NOT_RECONSTRUCTED]


def _exposure_ceiling(mk: str, hit: Any, c: Any, why: str) -> ResearchRow:
    """The indication's own printed frequency beside a drug whose lifetime exposure is not reconstructed (labeled Estimated)."""
    shown = f"{_pct(c.low)} to {_pct(c.high)}" if c.is_interval else _pct(c.high)
    caveat = (f"Estimated, not the chance of taking the drug. {c.note} Lifetime exposure itself is not reconstructed: {why}. "
              "A population figure, never multiplied into a value.")
    return _value(
        _R9, mk, f"{hit.label.capitalize()}: how often its indication occurs", PROBABILITY, genes=hit.genes,
        value=c.high if not c.is_interval else None, low=c.low if c.is_interval else None,
        high=c.high if c.is_interval else None, caveat=caveat,
        interval_kind=("the printed 95% confidence interval or the two sexes' figures" if c.is_interval else ""),
        details=(Detail("Measure", c.measure), Detail("Source", f"{c.source}; {c.year}")),
        units="probability", basis=f"{c.measure}, {c.year}",
        display=(("caption", f"{c.measure}"), ("interval" if c.is_interval else "value", shown)))


def _r9(facts: RunFacts, _b: Budget) -> list[ResearchRow]:
    from econ.research import exposure_reconstruction as er
    out = []
    for key, hit in _hits(facts).items():
        mk, label = f"pgx:exposure_bracket:{key}", f"{hit.label.capitalize()}: lifetime exposure, bracketed"
        if key in er.EXPOSURE_CEILINGS:
            out.append(_exposure_ceiling(mk, hit, er.EXPOSURE_CEILINGS[key], er.NOT_RECONSTRUCTED[key]))
        elif key in er.NOT_RECONSTRUCTED:
            out.append(_no(_R9, mk, label, NOT_COMPUTED, f"the lifetime exposure is not reconstructed for {hit.label}: "
                           f"{er.NOT_RECONSTRUCTED[key]}", hit.genes))
        elif key in er.RECONSTRUCTED:
            r = er.RECONSTRUCTED[key]
            lo, hi = r.lower, r.upper
            details = (Detail("Width", f"about {r.width_fold:.0f}-fold wide: a bracket this wide constrains a point estimate and "
                                       "does not pin one"),
                       Detail("Registered default", f"the engine's registered default ({r.registered_default:g}) falls "
                              + ("inside" if r.default_within_bracket else "outside") + " the bracket, which rules out only a "
                              "default outside the range its own evidence permits"),
                       Detail("Annual measure", r.annual_measure))
            out.append(_value(
                _R9, mk, label, PROBABILITY, low=lo, high=hi, genes=hit.genes, details=details,
                units=f"probability of ever taking the drug over a {r.window_years}-year adult window",
                interval_kind=(f"a bracket, not a distribution: the annual use prevalence (lower) to the {r.window_years}-year "
                               "accumulation that would hold if every user were a new starter (upper)"),
                caveat=("A population rate for US adults, not a forecast for this person, and never multiplied into a value: "
                        "weighting a conditional value by a probability known only within this bracket would invent precision."),
                display=(("caption", f"probability of ever taking {hit.label}"), ("interval", f"{_pct(lo)} to {_pct(hi)}"))))
    return out


# ── R12 linked_evidence: the decision's value from its parts; usually not computed, naming the missing part ───────────────

_R12 = _A("pgx.linked_evidence", "econ.research.linked_evidence", ("econ.research.linked_evidence",))
_AVOID = ("clopidogrel", "abacavir")


def _chains() -> dict[str, Any]:
    from econ.pathways.pgx.pgx_pathways import DRUG_GENE_PATHWAYS
    return {p.gene: p for p in DRUG_GENE_PATHWAYS}


def _r12_pathways() -> Iterable[str]:
    chains = _chains()
    return [k for k, s in _SPECS.items() if any(g in chains for g in s.genes)]


def _decision(gene: str, key: str, chain: Any, scenario_rrr: float | None = None) -> Any:
    """The registered chain as a linked decision: each part with the chain's citation, the effect from the effect gate, and a
    part the registry itself labels a default or an assumption marked as assumed."""
    from econ.parameters import params
    from econ.research import linked_evidence as le
    src = "; ".join(_pmids_in(chain.source)) or "the registered pathway chain"
    spec = _pgx_table().get(gene) or {}

    def part(name: str, v: float, assumed: bool = False) -> Any:
        return le.Component(name, float(v), src, "assumed" if assumed else "engine")
    rrr, _words = _effect(gene)
    basis = le.MEASURED if rrr is not None else le.UNKNOWN
    if rrr is None and scenario_rrr is not None:
        rrr, basis = scenario_rrr, le.ASSUMED          # RC2: the scenario effect, labeled assumed
    return le.LinkedDecision(
        key=f"pgx:{key}", kind=le.AVOID_DRUG if key in _AVOID else le.DOSE_CHANGE,
        risk=part("event risk per carrier", chain.p_event_given_exposure),
        effect_basis=basis,
        effect=(part("share of the risk the alternative removes", rrr, basis == le.ASSUMED) if rrr is not None else None),
        qaly_per_event=part("QALYs lost per event", chain.qaly_loss_per_event),
        event_cost_usd=part("cost per event", chain.event_cost, "default" in str(spec.get("adr_cost_label") or "").lower()),
        cost_fraction=le.Component("marginal cost fraction", float(params.value("marginal_cost_fraction")), "parameter registry",
                                   "engine"),
        switch_cost_usd=part("cost of acting on the genotype", chain.act_cost),
        switch_harm_qaly=part("QALYs lost to the alternative's own harm", chain.switch_harm_qaly,
                              "assumption" in chain.switch_harm_basis.lower()[:80]),
        price_year=price_year())


def _r12(facts: RunFacts, _b: Budget) -> list[ResearchRow]:
    from econ.research.linked_evidence import evaluate
    chains = _chains()
    out = []
    for key, hit in _hits(facts).items():
        for gene in (g for g in hit.genes if g in chains):
            mk, label = f"pgx:linked_evidence:{_slug(gene)}", f"{gene} and {hit.label}: value from linked evidence"
            if not hit.decision:
                out.append(_no(_R12, mk, label, NOT_APPLICABLE, _not_priced(hit), (gene,)))
                continue
            r = evaluate(_decision(gene, key, chains[gene]))
            t = r.get("threshold_effect")
            need = (f"; the alternative would have to remove at least {t:.2f} of the event risk for the decision to pay at the "
                    "engine's willingness to pay" if t is not None else "")
            sc = SCENARIO_RRR.get(gene)
            estimated = ""
            if r["value_usd"] is None and sc is not None:
                # ESTIMATE, NOT A REFUSAL (RC2): the chain on the scenario effect, labeled
                r = evaluate(_decision(gene, key, chains[gene], scenario_rrr=sc[0]))
                estimated = (f"the share of the event risk acting removes is not measured ({_effect(gene)[1]}); the scenario effect "
                             f"{sc[0]:g} is used: {sc[1]}")
            if r["value_usd"] is None:
                out.append(_no(_R12, mk, label, NOT_COMPUTED, "no linked-evidence value: the share of the event risk that acting "
                               f"on the genotype removes is not measured ({_effect(gene)[1]}){need}", (gene,)))
                continue
            if r["gaps"]:
                estimated = "; ".join(x for x in (estimated, "parts the registered chain labels a default or an assumption: "
                                                  + ", ".join(r["gaps"])) if x)
            out.append(_r12_value(hit, gene, mk, label, r, chains[gene], need, estimated=estimated))
    return out


def _r12_value(hit: _Hit, gene: str, mk: str, label: str, r: Mapping[str, Any], chain: Any, need: str,
               estimated: str = "") -> ResearchRow:
    text, _ = usd_text(float(r["value_usd"]))
    parts = (f"event risk per carrier {chain.p_event_given_exposure:g}; share removed {r['effect']:g} "
             f"({'assumed, a scenario' if estimated and 'scenario effect' in estimated else 'measured'}); QALYs lost per "
             f"event {chain.qaly_loss_per_event:g}; cost per event {exact_usd_text(chain.event_cost)[0]}; cost of acting "
             f"{exact_usd_text(chain.act_cost)[0]}; the alternative's own harm {chain.switch_harm_qaly:g} of a QALY")
    details = (Detail("Parts", parts),
               (Detail("Tier", f"ESTIMATED: {estimated}") if estimated else
                Detail("Tier", f"the linked-evidence model's {r['tier']} tier, by its own rule: every part carries the registered "
                               "chain's citation, none is labeled a default or an assumption, and the effect is measured")),
               Detail("Threshold", need.lstrip("; ") or "not formed"))
    caveat = (("ESTIMATED: built on a scenario effect or an assumed part, not a published effect that passed the evidence gate. "
               if estimated else "") + f"The decision's value built from its parts, per carrier per start, conditional on {hit.label} being prescribed. A "
              f"second model of the engine's own {hit.label} decision ({_SECTION_B}), shown as an alternative and never counted.")
    return _value(_R12, mk, label, NMB, status=CONDITIONAL, value=float(r["value_usd"]), genes=(gene,), perspective=PAYER,
                  units="USD per carrier per start", alternative_to=hit.decision, caveat=caveat, details=details,
                  sources=_pmids_in(chain.source), basis="value = QALYs gained x willingness to pay - net cost, from the chain's parts",
                  display=(("caption", "value from linked evidence, per carrier per start"), ("value", text)))


# ── R14 multi_outcome: whether the pathway's model counts the harms its intervention causes (model notes) ──────────────────

_R14 = _A("pgx.multi_outcome", "econ.research.multi_outcome", ("econ.research.multi_outcome",))
_COMPLETE = {"MODEL_COMPLETE": "complete", "MODEL_PARTIAL": "partial", "MODEL_ONE_SIDED": "one-sided"}


def _r14_pathways() -> Iterable[str]:
    from econ.research.multi_outcome import PATHWAYS
    return [k.removeprefix("benefit:pgx:") for k in PATHWAYS]


def _names(xs: Iterable[Any]) -> str:
    return ", ".join(o.name for o in xs) or "none"


def _r14(facts: RunFacts, _b: Budget) -> list[ResearchRow]:
    from econ.research.multi_outcome import PATHWAYS
    out = []
    for key, hit in _hits(facts).items():
        p = PATHWAYS.get(f"benefit:pgx:{key}")
        if p is None:
            continue
        c = p.completeness()
        reason = (f"the model's outcomes are {_COMPLETE.get(c.value, c.value)}: modeled, {_names(o for o in p.outcomes if o.modeled)}; "
                  f"harms the intervention can cause that are not modeled, {_names(p.unmodelled_harms)}; other consequences not "
                  f"modeled, {_names(o for o in p.outcomes if not o.modeled and o.direction.value != 'harm')}. "
                  + ("Every registered outcome is modeled." if c.permits_strongest_tier else
                     "A model that leaves out a consequence cannot reach the strongest tier: its favorable direction may stand "
                     "as a scenario, not as the incremental result."))
        out.append(_no(_R14, f"pgx:outcome_completeness:{key}", f"{hit.label.capitalize()}: the outcomes the model counts",
                       DESCRIBES_MODEL, reason, hit.genes))
    return out


# ── R16 pathway_model_selection: the strongest available model, and on whose behalf ────────────────────────────────────────

_R16 = _A("pgx.pathway_model_selection", "econ.research.pathway_model_selection",
          ("econ.research.pathway_model_selection", "econ.research.vha_antiplatelet_model", "econ.research.conditional_pgx_model"))
_SELECTION = {"dpyd": "fluoropyrimidine_toxicity"}


def _r16_pathways() -> Iterable[str]:
    from econ.methods.exposure_semantics import PRX_SEMANTICS
    return [k for k in _SPECS if _SELECTION.get(k, k) in PRX_SEMANTICS]


def _r16(facts: RunFacts, _b: Budget) -> list[ResearchRow]:
    from econ.research.pathway_model_selection import ModelBasis, select
    keys = set(_r16_pathways())
    out = []
    for key, hit in _hits(facts).items():
        if key not in keys:
            continue
        mk, label = f"pgx:model_selection:{key}", f"{hit.label.capitalize()}: the model selected to price it"
        if not hit.decision:
            out.append(_no(_R16, mk, label, NOT_APPLICABLE, _not_priced(hit), hit.genes))
            continue
        s = select(_SELECTION.get(key, key), hit.genes[0])
        if s.basis is ModelBasis.DIRECT_PUBLISHED_ECONOMIC_MODEL:
            out.append(_r16_direct(hit, mk))
        elif s.basis is ModelBasis.SYNTHESIZED_DECISION_MODEL:
            out.append(_no(_R16, mk, label, DESCRIBES_MODEL, "the model selected is the synthesized two-arm decision model, per "
                           "identified carrier, because no published evaluation prices this decision; its value is the "
                           "conditional decision model's row in this section and is not repeated here", hit.genes))
        else:
            gene = hit.genes[0]
            why = (f"no published evaluation prices this decision and the two-arm model's effect is not supported "
                   f"({_effect(gene)[1]})" if gene in _pgx_table() else "no published model and no registered decision parameters")
            out.append(_no(_R16, mk, label, NOT_COMPUTED, f"no model is selected: {why}, so there is nothing to select", hit.genes))
    return out


def _r16_direct(hit: _Hit, mk: str) -> ResearchRow:
    """The published Veterans strategy, per patient tested, with its 2020 cost restated before the net benefit is formed."""
    from econ.parameters import params
    from econ.research.vha_antiplatelet_model import PMID, build
    m = build()
    dq, dc0 = float(m.delta_qaly_per_patient), float(m.delta_cost_per_patient)
    dc = restate_usd(dc0, m.price_year)
    nmb = float(params.value("wtp_per_qaly")) * dq - dc
    text, _ = usd_text(nmb)
    details = (Detail("Published", f"{dq:g} QALYs gained and a cost difference of {exact_usd_text(dc0)[0]} per patient tested in "
                                   f"{m.price_year} dollars ({exact_usd_text(dc)[0]} in {price_year()} dollars), {m.horizon}, "
                                   f"{m.perspective}; dominant in {_pct(m.probability_dominant)} of the published simulations"),
               Detail("Price year", f"the module's own figure sets the {price_year()} willingness to pay against {m.price_year} "
                                    "dollars; here the published cost is restated first"),
               Detail("Strategy", "escalation of carriers and de-escalation of noncarriers together; escalation alone does not "
                                  "pay, by the paper's own scenario"))
    caveat = ("Not this person's value: a published result per patient tested, for Veterans facing a P2Y12 choice after an acute "
              "coronary syndrome or PCI, a history no run records. A second model of the engine's own clopidogrel decision "
              f"({_SECTION_B}), shown as an alternative and never counted.")
    return _value(_R16, mk, f"{hit.label.capitalize()}: the model selected to price it", NMB, status=CONDITIONAL, value=nmb,
                  genes=hit.genes, perspective=POPULATION, alternative_to=hit.decision, caveat=caveat, details=details,
                  units="USD per patient tested (Veterans after an acute coronary syndrome or PCI, 12 months)",
                  sources=(f"PMID {PMID}",), basis="a direct published economic model, preferred over the synthesized one",
                  display=(("caption", f"{_POP_TEST} net benefit per patient tested, if facing that choice"), ("value", text)))


# ── R22 pgx_medication_context: one genotype, its economic state under this run's stated medications ───────────────────────

_R22 = _A("pgx.medication_context", "econ.research.pgx_medication_context", ("econ.research.pgx_medication_context", _TRIG))
_OPPORTUNITY = {
    "current": "a prescribing decision is live now: clopidogrel is a stated current drug",
    "future_or_current_unknown": "not recorded: no clopidogrel is stated, so the drug may already be in play and nobody wrote it "
                                 "down; silence is not a negative",
    "future_only": "asked and never taken: only a future decision remains",
    "historical_only": "the exposure has ended: relevant context, not a live decision",
}
_CATEGORY = {"bookable_present_value": "bookable as present value", "conditional_option": "a conditional option, not bookable",
             "narrowed_conditional_option": "a narrowed conditional option, not bookable",
             "retrospective_context": "retrospective context, not bookable"}


def _r22_applies(facts: RunFacts) -> Applicability:
    if "clopidogrel" in _hits(facts):
        return Applicability(True)
    return Applicability(False, "no CYP2C19 poor or intermediate metabolizer result: the medication-context model covers the "
                                "clopidogrel decision only")


def _r22(facts: RunFacts, _b: Budget) -> list[ResearchRow]:
    from core.clinical_state_context import ClinicalStateContext, Medication, MedicationStatus
    from econ.research.pgx_medication_context import resolve_medication_context
    hit = _hits(facts)["clopidogrel"]
    base = facts.clinical_state if isinstance(facts.clinical_state, ClinicalStateContext) else ClinicalStateContext()
    meds = tuple(Medication(ingredient=d, status=MedicationStatus.ACTIVE, source="the run's stated current drugs")
                 for d in facts.current_drugs)
    res = resolve_medication_context(base.with_modality(medications=meds), case_id="this run")
    v = res.value
    who = hit.phenotype or "the engine's CYP2C19 clopidogrel decision"
    details = [Detail("Decision opportunity", _OPPORTUNITY.get(res.decision.value, res.decision.value)),
               Detail("Realization", res.canonical_state.realization.value.replace("_", " ")),
               Detail("Genome's share", "unresolved in every medication state: no US CYP2C19 testing rate is sourced, so the "
                                        "share of the decision a genome adds over usual care cannot be established")]
    if res.missing_circumstance:
        details.append(Detail("Missing circumstance", "whether a P2Y12 inhibitor decision is pending, after an acute coronary "
                                                      "syndrome or PCI for which clopidogrel would be considered"))
    caveat = ("Only the run's stated current drugs are read, as active; a past or never-taken drug is not something a run records, "
              f"so an unstated drug stays not recorded. Read for {who}; the module's own synthetic cases are not shown. The payoff "
              "is shown only when the decision is live, and it is the registered pathway chain's, a second model of the engine's "
              f"own clopidogrel decision ({_SECTION_B}).")
    payoff = v.total_management_payoff.value
    if v.bookable_as_present_value and payoff is not None and hit.decision:
        text, _ = usd_text(float(payoff))
        return [_value(_R22, "pgx:medication_context:clopidogrel", "Clopidogrel: the medication context", NMB, value=float(payoff),
                       genes=hit.genes, perspective=PAYER, alternative_to=hit.decision, details=details, caveat=caveat,
                       units="USD per carrier facing the decision now (total management value, not the genome's share)",
                       display=(("caption", "the decision is live: total management value of the right prescribing decision"),
                                ("value", text)))]
    if v.bookable_as_present_value:
        details.append(Detail("Payoff", "not shown: the engine prices no clopidogrel decision for this genome, so there is "
                                        "nothing for this second model to re-price"))
    # a state has no figure, so the row type attaches no research caveat: it is stated in the row's own words
    return [_value(_R22, "pgx:medication_context:clopidogrel", "Clopidogrel: the medication context", STATE, genes=hit.genes,
                   details=details, caveat=f"{RESEARCH_CAVEAT} {caveat}",
                   display=(("value", _CATEGORY.get(v.category.value, v.category.value.replace("_", " "))),))]


# ── R23 pgx_triggers: the chance of facing the decision, and whether standard care tests first (no quoted text) ──────────

_R23 = _A("pgx.triggers", _TRIG, (_TRIG,))


def _standard_care(cf: Any) -> str:
    if cf.standard_care_tests_before_dosing and cf.jurisdiction_matches:
        rec = "a US guideline recommends testing before the drug is given"
    elif cf.standard_care_tests_before_dosing:
        rec = (f"the pre-treatment testing recommendation on record is not a US one ({cf.guideline_jurisdiction}), so it cannot "
               "set a US counterfactual")
    else:
        rec = "no guideline recommends testing before the drug is given"
    u = cf.real_world_uptake
    rng = f"range {u.low:g} to {u.high:g}" if u.low is not None and u.high is not None else "no range"
    uptake = (f"observed testing uptake {u.value:g} ({rng})" if u.is_usable else f"real-world testing uptake is not sourced ({rng})")
    a = cf.action_given_tested
    acted = f"; a tested carrier's prescription changes in {a.value:g} of cases" if a.is_usable else ""
    averted = ("standard care already averts the outcome" if cf.health_value_already_averted
               else "standard care does not already avert the outcome")
    return f"{rec}; {uptake}{acted}; {averted}"


def _r23(facts: RunFacts, _b: Budget) -> list[ResearchRow]:
    from econ.research.pgx_triggers import COUNTERFACTUALS, TRIGGERS
    out = []
    for key, hit in _hits(facts).items():
        if key not in _TRIGGER:
            continue
        tid, cid = _TRIGGER[key]
        t, cf = TRIGGERS[tid], COUNTERFACTUALS[cid]
        mk, label = f"pgx:trigger:{key}", f"{hit.label.capitalize()}: the chance of facing the decision"
        care = _standard_care(cf)
        if t.trigger_probability is None:
            out.append(_no(_R23, mk, label, NOT_COMPUTED, "the probability of facing the decision is not resolved ("
                           + "; ".join(t.unresolved_links) + f"). Standard care: {care}", hit.genes))
            continue
        p, horizon = _trigger_p(key)
        details = (Detail("Event", f"{t.clinical_event}, then {t.drug_or_action}"), Detail("Standard care", care))
        out.append(_value(
            _R23, mk, label, PROBABILITY, value=float(t.trigger_probability), genes=hit.genes, details=details,
            units=f"probability over {horizon}",
            caveat=(f"A population rate ({t.population}), not a forecast for this person: their age, sex and history are not "
                    "individualized. Never multiplied into a value here."),
            display=(("caption", "probability of facing the decision"), ("value", f"{_pct(p or 0.0)} over {horizon}"))))
    return out


# ── R24 phenotype_frequency: how common the phenotype is in the estimated ancestry group (License NOT VERIFIED) ──────────

_R24 = _A("pgx.phenotype_frequency", "econ.research.phenotype_frequency", ("econ.research.phenotype_frequency",))
_FREQ_GENES = ("TPMT", "NUDT15", "CYP3A5")
_CPIC_GROUP = {"EUR": ("European",), "EAS": ("East Asian",), "AMR": ("Latino",), "SAS": ("Central/South Asian",),
               "AFR": ("Sub-Saharan African", "African-American/Afro-Caribbean")}
#: every CPIC group, in the table's order: the interval shown when the run's ancestry is unknown (RC2)
_ALL_CPIC_GROUPS = tuple(grp for gs in _CPIC_GROUP.values() for grp in gs)
_PHEN_KEY = {"PM": "poor_metabolizer", "IM": "intermediate_metabolizer"}
_LICENSE = ("License NOT VERIFIED: the license of the source's frequency table (CPIC) could not be read, so it is not for "
            "redistribution until confirmed (owner decision 8, open).")


def _called(facts: RunFacts) -> list[tuple[str, str, str]]:
    out = []
    for g in _FREQ_GENES:
        r = (facts.pgx_per_gene or {}).get(g) or {}
        code = str(r.get("phenotype_code") or "")
        if (r.get("callable_variants") or 0) > 0 and code and code != "IND" and not r.get("indeterminate"):
            out.append((g, code, str(r.get("phenotype") or code)))
    return out


def _r24_applies(facts: RunFacts) -> Applicability:
    if _called(facts):
        return Applicability(True)
    return Applicability(False, "this genome has no TPMT, NUDT15 or CYP3A5 phenotype call, the genes whose phenotype frequency by "
                                "ancestry is tabulated (each is indeterminate or untyped in this run)")


def _r24(facts: RunFacts, _b: Budget) -> list[ResearchRow]:
    from econ.research import phenotype_frequency as pf
    anc = facts.ancestry.strip().upper()
    groups = _CPIC_GROUP.get(anc, ())
    out = []
    for g, code, phen in _called(facts):
        mk, label = f"pgx:phenotype_frequency:{g.lower()}", f"{g} {phen}: how common it is in the estimated ancestry group"
        unmapped = ""
        if not groups:
            # ESTIMATE, NOT A REFUSAL (RC2, the project's rule of 2026-11-29): with no ancestry group, every CPIC group's frequency is
            # shown as the interval, flagged; the label says the person's group is unknown
            unmapped = ("this run has no ancestry estimate" if not anc else
                        f"the run's ancestry estimate ({facts.ancestry}) does not map to a CPIC group")
            groups = _ALL_CPIC_GROUPS
        if g != "CYP3A5" and code not in _PHEN_KEY and not (code == "NM" and g in _THREE_PHENOTYPE_GENES):
            out.append(_no(_R24, mk, label, NOT_COMPUTED, f"the table holds only the intermediate and poor metabolizer "
                           f"frequencies of {g}, so a {phen} result has none", (g,)))
            continue
        known = _frequencies(pf, g, code, groups)
        if not known:
            out.append(_no(_R24, mk, label, NOT_COMPUTED, f"CPIC reports no {g} frequency for this phenotype in the "
                           f"{' or '.join(groups)} group; absent is not zero", (g,)))
            continue
        out.append(_r24_value(g, mk, label, anc, known, unmapped=unmapped))
    return out


#: the genes whose CPIC phenotypes are exactly normal, intermediate and poor metabolizer, so the normal share is the complement of the other two
_THREE_PHENOTYPE_GENES = frozenset({"TPMT", "NUDT15"})


def _frequencies(pf: Any, g: str, code: str, groups: Sequence[str]) -> list[tuple[str, float]]:
    """(CPIC group, the share with this genome's phenotype) where the table reports one. CYP3A5 is tabulated by its
    non-expressers, so an expresser's share is the complement (the module's own reading in `actionable_frequency`)."""
    out = []
    for grp in groups:
        if g == "CYP3A5":
            x = pf.frequency(g, "poor_metabolizer", grp)
            x = x if code == "PM" or x is None else round(1.0 - x, 6)
        elif code == "NM" and g in _THREE_PHENOTYPE_GENES:
            # L12 (2026-12-02): TPMT and NUDT15 have three CPIC phenotypes, so a Normal Metabolizer's share is what the intermediate and poor shares
            # leave; computed only where CPIC reports both for the group (absent is not zero)
            im, pm = pf.frequency(g, "intermediate_metabolizer", grp), pf.frequency(g, "poor_metabolizer", grp)
            x = None if im is None or pm is None else round(1.0 - im - pm, 6)
        else:
            x = pf.frequency(g, _PHEN_KEY[code], grp)
        if x is not None:
            out.append((grp, float(x)))
    return out


def _r24_value(g: str, mk: str, label: str, anc: str, known: Sequence[tuple[str, float]], unmapped: str = "") -> ResearchRow:
    from econ.research import phenotype_frequency as pf
    vals = [v for _, v in known]
    shown = (("value", f"{_pct(vals[0])} of the {known[0][0]} group"),) if len(known) == 1 else (
        ("interval", " to ".join(f"{_pct(v)} ({grp})" for grp, v in sorted(known, key=lambda x: x[1]))),)
    details = [Detail("Ancestry", (f"ESTIMATED: {unmapped}, so the frequency is shown across every CPIC group "
                                   f"({', '.join(grp for grp, _ in known)}); the person's own group is not known") if unmapped else
                      f"the run's estimate ({anc}) read as CPIC's {' or '.join(grp for grp, _ in known)} group: an "
                      "estimate, not a declared ancestry")]
    misfit = [] if g == "CYP3A5" else [(grp, m) for grp, _ in known if (m := pf.misfit_against_registered(g, grp)) is not None]
    if misfit:
        details.append(Detail("Registered share", "the engine's one registered thiopurine share "
                              f"({pf.REGISTERED_THIOPURINE_PREVALENCE:g}) is " + ", ".join(f"{m:g} times the {grp} group's "
                              "actionable share" for grp, m in misfit)))
    return _value(_R24, mk, label, FREQUENCY, value=vals[0] if len(vals) == 1 else None,
                  low=min(vals) if len(vals) > 1 else None, high=max(vals) if len(vals) > 1 else None, genes=(g,),
                  details=tuple(details), units="share of the ancestry group with this phenotype",
                  interval_kind="the CPIC groups the ancestry estimate could map to" if len(vals) > 1 else "",
                  caveat=(f"{_LICENSE} The ancestry group is the run's estimate. A population frequency, not a statement about "
                          "this person; absent from the table is not zero."),
                  display=(("caption", "share with this phenotype (CPIC)"), *shown))


# ── R28 replacement_testing: the payer's avoided reactive assay, as a second model of the replacement-cost arm ────────────

_R28 = _A("pgx.replacement_testing", "econ.research.replacement_testing",
          ("econ.research.replacement_testing", "econ.audit.attribution_model", _TRIG))


def _claimed(facts: RunFacts) -> set[str]:
    return {str(t.get("cpt")) for t in (facts.substitution_econ or {}).get("tests") or () if isinstance(t, Mapping)}


def _genes_called(facts: RunFacts, label: str) -> bool:
    return all(g.strip() in facts.available_genes for g in str(label).split("/") if g.strip())


def _r28_applies(facts: RunFacts) -> Applicability:
    from econ.audit.attribution_model import ATTRIBUTIONS
    if not facts.substitution_econ:
        return Applicability(False, "the engine's replacement-cost arm is not in this run, so there is nothing to re-price")
    if facts.input_type != "wgs" or not _claimed(facts):
        return Applicability(False, "a consumer array is not a clinical assay and does not substitute for one, so the engine's "
                                    "replacement-cost arm claims no assay for this input and this model has nothing to re-price")
    claimed = _claimed(facts)
    if not any(a.avoided_test_cpt in claimed and _genes_called(facts, a.gene) for a in ATTRIBUTIONS.values()):
        return Applicability(False, "the replacement-cost arm claims none of the four assays this model prices for a gene this "
                                    "run called")
    return Applicability(True)


def _r28(facts: RunFacts, _b: Budget) -> list[ResearchRow]:
    from econ.audit.attribution_model import ATTRIBUTIONS
    from econ.research.replacement_testing import REPLACEMENT_PATHWAYS
    claimed, out = _claimed(facts), []
    for pw, a in ATTRIBUTIONS.items():
        if a.avoided_test_cpt not in claimed or not _genes_called(facts, a.gene):
            continue
        mk, label = f"pgx:replacement:{pw}", f"{a.gene}: the avoided reactive assay (CPT {a.avoided_test_cpt})"
        rp = REPLACEMENT_PATHWAYS.get(_REPLACEMENT.get(pw, ""))
        adequacy = (rp.adequacy.value.replace("_", " ") if rp else "not recorded")
        if not a.substitution_valid:
            out.append(_no(_R28, mk, label, NOT_COMPUTED, f"not a valid analytical substitute ({adequacy}), so it contributes "
                           "nothing, which is not a zero-priced test", (a.gene,)))
            continue
        lo, hi = a.replacement_value(a.uptake.low), a.replacement_value(a.uptake.high)
        if lo is None or hi is None:
            out.append(_no(_R28, mk, label, NOT_COMPUTED, "the probability the assay would ever be ordered is unresolved ("
                           + "; ".join(a.trigger.unresolved_links) + ")", (a.gene,)))
            continue
        out.append(_r28_value(a, mk, label, adequacy, min(lo, hi), max(lo, hi)))
    return out


def _r28_value(a: Any, mk: str, label: str, adequacy: str, lo: float, hi: float) -> ResearchRow:
    shown = (f"none at zero uptake; {usd_text(hi)[0]} at the uptake ceiling ({a.uptake.high:g})" if lo == 0 else _range(lo, hi))
    details = (Detail("Substitution", f"{adequacy}: the result reads the positions the assay interrogates"),
               Detail("Assay price", f"{exact_usd_text(a.avoided_test_cost)[0]} for CPT {a.avoided_test_cpt}, the 2025 fee "
                                     f"schedule's derived national amount restated to {price_year()} dollars"),
               Detail("Uptake", f"one number for both mechanisms, from {a.uptake.low:g} to {a.uptake.high:g}: a test not ordered "
                                "cannot be avoided, and the health increment of the same result falls as uptake rises"))
    caveat = ("A second model of the engine's replacement-cost arm, which lists this assay at its fee-schedule rate where it would "
              "be indicated: this one weights the avoided assay by the probability it would ever be ordered (a population-average "
              "trigger, US adults) and by real-world testing uptake (unsourced). Never added to the arm, to the health value of the "
              "same result or to anything else.")
    return _value(_R28, mk, label, COST, status=CONDITIONAL, low=lo, high=hi, genes=(a.gene,), perspective=POPULATION,
                  alternative_to=f"replacement_cost:{a.avoided_test_cpt}", details=details, caveat=caveat,
                  units="USD of avoided assay cost to the payer, per US adult aged 20 or over (expected, discounted)",
                  interval_kind="across real-world testing uptake, from no routine testing to one dedicated program",
                  display=(("caption", f"{_POP_AVG} the payer's expected avoided assay cost"), ("interval", shown)))


# ── R31 value_ledger: the genome-attributable share, from the ledger gated to this genome's actionable pathways ────────────

_R31 = _A("pgx.value_ledger", "econ.research.value_ledger",
          ("econ.research.value_ledger", "econ.audit.frontier_ledger", "econ.audit.attribution_model", _TRIG,
           "econ.research.multi_outcome"))


_HARMS = {"one_sided": "one-sided: a harm the intervention can cause is registered and not modeled",
          "modeled": "modeled: every registered harm is in the model",
          "unassessed": "unassessed: the pathway is not in the harm registry"}


def _r31(facts: RunFacts, _b: Budget) -> list[ResearchRow]:
    from econ.audit.attribution_model import ATTRIBUTIONS
    from econ.audit.frontier_ledger import build_ledger
    out = []
    for key, hit in _hits(facts).items():
        pw = _ATTRIBUTION.get(key)
        if pw is None:
            continue
        a = ATTRIBUTIONS[pw]
        mk, label = f"pgx:value_ledger:{pw}", f"{hit.label.capitalize()}: the genome-attributable share"
        if not hit.decision:
            out.append(_no(_R31, mk, label, NOT_APPLICABLE, _not_priced(hit), hit.genes))
            continue
        # gated to the genes this genome is actionable on, not every gene it genotyped: the ledger's own gate asks only whether a
        # gene was called, so given every called gene it would book a pathway for a genome that carries nothing on it
        genes = {g.strip() for g in a.gene.split("/") if g.strip()}
        # the ledger's row gate reads the finding id `pgx:HLA-B*57:01` as `HLA-B*57` (it splits on every colon) while its pathway
        # loop checks the full label, so an HLA-B*57:01 positive given only the label would lose its abacavir rows: pass both
        genes |= {g.split(":")[0] for g in genes if ":" in g}
        led = build_ledger(genes)
        row = next((r for r in led.rows if r.economic_benefit_id == f"benefit:pgx:{pw}"), None)
        if row is None or row.genomic_incremental_value is None or a.health_range is None:
            why = (row.blocked_reason if row is not None else "") or "the ledger holds no row for it"
            out.append(_no(_R31, mk, label, NOT_COMPUTED, f"the ledger books nothing for this pathway: {why}", hit.genes))
            continue
        out.append(_r31_value(facts, hit, a, led, row, mk, label))
    return out


def _r31_value(facts: RunFacts, hit: _Hit, a: Any, led: Any, row: Any, mk: str, label: str) -> ResearchRow:
    from econ.parameters import params
    from econ.research.value_ledger import GenomeAttributableValue
    lo, hi = a.health_range
    t = a.trigger
    same = "equal to" if abs(float(t.discount_rate) - float(params.value("discount_rate"))) < 1e-12 else "unlike"
    ok = led.conditional_payoff_reconciliation()["reconciles"] and GenomeAttributableValue(led).reconcile()["reconciles"]
    payer = ("its own row in the payer arm (the replacement-testing row), never added to this one" if facts.input_type == "wgs"
             else "claimed only for a whole-genome input: a consumer array does not substitute for the assay")
    acted = a.counterfactual.action_given_tested if a.counterfactual is not None else None
    link = (f"{a.action_given_tested:g}" if acted is not None and acted.is_usable else
            f"{a.action_given_tested:g}, because the acted-on share is not sourced and that is the value least favorable to "
            "the genome")
    details = (Detail("Uptake", f"the share standard care would reach is uptake x acted on ({a.uptake.low:g} to "
                                f"{a.uptake.high:g} x {link}); booked at the end least favorable to the genome"),
               Detail("Total management value", f"{usd_text(float(a.total_management_value))[0]} however the decision is "
                                                "reached: not the genome's share, and not added to it"),
               Detail("Payoff if triggered", f"{exact_usd_text(float(a.payoff_if_triggered))[0]}, the registered pathway "
                                             "chain's net benefit at the engine's willingness to pay"),
               Detail("Discounting", f"to the trigger's mid-horizon at {_pct(t.discount_rate)}, the trigger model's own rate, "
                                     f"{same} the engine's"),
               Detail("Payer arm", f"the avoided assay is {payer}"),
               Detail("Harms", _HARMS.get(row.harm_registry_status, row.harm_registry_status.replace("_", " "))),
               Detail("Reconciliation", "the ledger's figures are filters over its rows, and they reconcile" if ok else
                                        "the ledger's figures do not reconcile with its rows"))
    caveat = (f"A second model of the engine's own {hit.label} decision ({_SECTION_B}), shown as an alternative and never counted, "
              "and not a forecast for this person: the chain's payoff weighted by a population-average probability of facing the "
              f"decision ({t.population}) and scaled by the share usual care would not reach. No total is formed across pathways "
              "or beneficiaries.")
    return _value(_R31, mk, label, NMB, status=CONDITIONAL, value=float(row.genomic_incremental_value), low=float(lo),
                  high=float(hi), genes=hit.genes, perspective=POPULATION, alternative_to=hit.decision, details=details,
                  caveat=caveat, units="USD per US adult aged 20 or over (expected, discounted), individual arm",
                  interval_kind="across real-world testing uptake (unsourced), the booked end least favorable to the genome",
                  display=(("caption", f"{_POP_AVG} the genome-attributable expected value, individual arm"),
                           *_shown(float(row.genomic_incremental_value), float(lo), float(hi))))


# ── R33 vha_antiplatelet_model: the Veterans strategy, which applies only after ACS or PCI (a model note) ──────────────────

_R33 = _A("pgx.vha_antiplatelet", "econ.research.vha_antiplatelet_model", ("econ.research.vha_antiplatelet_model",))


def _r33(facts: RunFacts, _b: Budget) -> list[ResearchRow]:
    from econ.research.vha_antiplatelet_model import PMID, build
    hit = _hits(facts)["clopidogrel"]
    m, alone = build(currently_eligible=False), build("escalation_only")
    verdict = ("escalation alone does not pay by the paper's own scenario" if alone.delta_cost_per_patient is None
               else "escalation alone is priced on its own")
    reason = (f"{_POP_TEST} the published Veterans model prices CYP2C19-guided P2Y12 selection per patient tested, over "
              f"{m.horizon}, for a person facing that choice after an acute coronary syndrome or PCI; it needs de-escalation of "
              f"noncarriers as well as escalation of carriers, and {verdict}. "
              "A run never records an acute coronary syndrome or PCI, so this model "
              "describes the strategy, not this genome: for this run the decision has not arisen, a true modeled zero. Where the "
              "run carries the engine's clopidogrel decision, the model-selection row shows the per-tested figure, badged as a "
              "population value.")
    return [_no(_R33, "pgx:vha_antiplatelet", "Genotype-guided P2Y12 selection after an acute coronary syndrome or PCI",
                DESCRIBES_MODEL, reason, hit.genes, (f"PMID {PMID}",))]


# ── L6 exposure_tree: the option over drugs not yet taken, bounded, never summed ───────────────────────────────────────────

_L6 = _A("pgx.exposure_tree", "econ.lifecourse.exposure_tree", ("econ.lifecourse.exposure_tree", _TRIG))
_STANDARD = ("standard dose", "standard dosing", "standard initial dose", "generally well-tolerated", "generally well tolerated")
_CHANGE = ("reduc", "lower", "avoid", "alternative", "increase", "higher", "limit", "monitor", "caution", "titrat", "contraind")


def _l6_applies(facts: RunFacts) -> Applicability:
    if _actionable(facts):
        return Applicability(True)
    return Applicability(False, "no actionable pharmacogenomic phenotype in this run's PGx result, so there is no drug option")


def _pathway_of(f: Mapping[str, Any]) -> str:
    g, drug = str(f.get("gene") or ""), str(f.get("drug") or "").lower()
    return next((k for k, s in _SPECS.items() if g in s.genes and any(w in drug for w in s.words)), "")


def _l6(facts: RunFacts, _b: Budget) -> list[ResearchRow]:
    from econ.lifecourse.exposure_tree import DrugOption, summarize
    options, horizons = [], {}
    for f in _actionable(facts):
        if str(f["drug"]) in horizons:
            continue
        rec = str(f.get("recommendation") or "").strip().lower()
        no_change = rec.startswith(_STANDARD) and not any(w in rec for w in _CHANGE)
        pw = _pathway_of(f)
        p, horizon = _trigger_p(pw) if pw else (None, "")
        measured = bool(pw) and _effect(str(f["gene"]))[0] is not None
        drug = str(f["drug"])
        horizons[drug] = horizon
        options.append(DrugOption(drug=drug, gene=str(f["gene"]), phenotype=str(f.get("phenotype") or ""),
                                  action="no_change" if no_change else "monitor", guideline="", strength="", p_exposure=p,
                                  exposure_source=_TRIG if p is not None else "",
                                  outcome_evidence="measured" if measured else "none"))
    # the run's stated current drugs are generic names ("clopidogrel"); the options carry the PGx result's labels
    current = tuple(o.drug for o in options if any(d and d in o.drug.lower() for d in facts.current_drugs))
    s = summarize(options, current_age=float(facts.age or 0.0), documented_current_drugs=current)
    genes = tuple(dict.fromkeys(o.gene for o in options))
    mk, label = "pgx:exposure_tree", "Drugs this genotype changes: the chance of any exposure"
    act, unknown = s["actionable_drugs"], s["drugs_without_exposure_probability"]
    if not act:
        return [_no(_L6, mk, label, NOT_APPLICABLE, "every drug the PGx result lists for this phenotype is at its standard dose, so "
                    "the genotype changes no drug choice and there is no option to bound", genes)]
    if s["p_any_exposure_bounds"] is None:
        which = (f"the one drug this genotype changes ({act[0]}) has no" if len(act) == 1 else
                 f"none of the {len(act)} drugs this genotype changes ({', '.join(act)}) has a")
        return [_no(_L6, mk, label, NOT_COMPUTED, f"the chance of any exposure cannot be bounded: {which} sourced exposure "
                    f"probability; no money is shown, because {s['option_value_reason']}", genes)]
    lo, hi = s["p_any_exposure_bounds"]
    hi = 1.0 if unknown else hi
    sourced = [f"{o.drug} {_pct(o.p_exposure)} over {horizons[o.drug]}" for o in options
               if o.actionable and o.p_exposure is not None]
    details = (Detail("Options", ", ".join(act)),
               Detail("Sourced exposure probabilities", "; ".join(sourced)),
               Detail("No sourced exposure probability", ", ".join(unknown) or "none"),
               Detail("Standard dose for this phenotype (not options)", ", ".join(s["not_actionable_drugs"]) or "none"),
               Detail("Exposure now", s["current_realized_value_note"]),
               Detail("Money", "none: " + s["option_value_reason"] if s["option_value"] is None else "not shown here"))
    caveat = ("Probabilities are never added: the chance of at least one exposure lies between the largest single probability and "
              "their sum capped at one (Frechet bounds), and a drug with no sourced probability leaves the upper bound at one. "
              "Each probability is a population rate (US adults) over its own horizon, not a forecast for this person. Money "
              "needs a sourced exposure probability, a measured outcome effect and a sourced value per exposure for every option.")
    kind = ("Frechet bounds; the upper bound is one because " + f"{len(unknown)} of the {len(act)} options have no sourced "
            "probability (the module's own upper bound covers only the options with one)" if unknown else "Frechet bounds")
    one = _pct(lo) == _pct(hi)
    shown = ("value", _pct(lo)) if one else ("interval", f"{_pct(lo)} to {_pct(hi)}")
    return [_value(_L6, mk, label, PROBABILITY, value=float(lo) if one else None, low=None if one else float(lo),
                   high=None if one else float(hi), genes=genes, details=details, caveat=caveat,
                   units="probability of at least one exposure to a drug this genotype changes",
                   interval_kind="" if one else kind,
                   display=(("caption", "chance of at least one exposure (bounds, never a sum)"), shown))]


# ── R27 psa.cyp2c19_sensitivity: the one-way sensitivity on the CYP2C19 trigger link ───────────────────────────────────────

_R27 = _A("pgx.cyp2c19_sensitivity", "econ.research.psa", ("econ.research.psa", "econ.audit.attribution_model", _TRIG))


def _r27(facts: RunFacts, _b: Budget) -> list[ResearchRow]:
    from econ.audit.attribution_model import ATTRIBUTIONS
    from econ.parameters import params
    from econ.research import psa
    from econ.research.pgx_triggers import CLOPIDOGREL_TRIGGER as t
    hit = _hits(facts)["clopidogrel"]
    mk, label = "pgx:cyp2c19_sensitivity", "Clopidogrel: one-way sensitivity on the decision link"
    if not hit.decision:
        return [_no(_R27, mk, label, NOT_APPLICABLE, _not_priced(hit), hit.genes)]
    out = psa.cyp2c19_sensitivity()
    det = float(out["deterministic"])
    ends = [float(v) for v in out["one_way"].values()]
    lo, hi = min(ends), max(ends)
    payoff = float(ATTRIBUTIONS["cyp2c19_clopidogrel"].payoff_if_triggered)
    same = "equal to" if abs(float(t.discount_rate) - float(params.value("discount_rate"))) < 1e-12 else "unlike"
    details = (Detail("Scaling", "the value is proportional to the link: at 0.75, 0.50 and 0.25 it is that share of the value at "
                                 "1.0, its declared upper bound"),
               Detail("Payoff if triggered", f"{exact_usd_text(payoff)[0]}, the registered pathway chain's net benefit"),
               Detail("Trigger", f"{_pct(t.event_probability.value)} over {t.time_horizon_years:g} years ({t.population}), a "
                                 "first heart attack, then a P2Y12 decision"),
               Detail("Discounting", f"to the {t.time_to_trigger:g}-year mid-horizon at {_pct(t.discount_rate)}, the trigger "
                                     f"model's own rate, {same} the engine's"))
    caveat = ("A one-way sensitivity, not a probabilistic analysis: neither link has a published interval. The total management "
              "value, however the decision is reached, not the genome's share, weighted by a population-average trigger: not a "
              "forecast for this person. A second model of the engine's own clopidogrel decision "
              f"({_SECTION_B}), shown as an alternative and never counted.")
    return [_value(_R27, mk, label, NMB, status=CONDITIONAL, value=det, low=lo, high=hi, genes=hit.genes, perspective=POPULATION,
                   alternative_to=hit.decision, details=details, caveat=caveat,
                   units="USD per US adult aged 20 or over (expected, discounted), total management value",
                   interval_kind=("one-way: the link from a first heart attack to a P2Y12 decision, from its declared upper "
                                  "bound 1.0 down to 0.25"),
                   display=(("caption", f"{_POP_AVG} expected value of the decision, total management value"),
                            *_shown(det, lo, hi)))]


def _clopidogrel_applies(facts: RunFacts) -> Applicability:
    if "clopidogrel" in _hits(facts):
        return Applicability(True)
    return Applicability(False, "no CYP2C19 poor or intermediate metabolizer result, and the engine prices no clopidogrel decision "
                                "for this genome")


def _attribution_pathways() -> Iterable[str]:
    return _ATTRIBUTION


# ── DA drug_action_econ: acting against not acting, the guideline's text left out (owner, 2026-12-13) ───────────────────────

_DA = _A("pgx.drug_action", "econ.research.drug_action_econ", ("econ.research.drug_action_econ",))
_DA_GAP = _A("pgx.drug_action_gaps", "econ.research.drug_action_econ", ("econ.research.drug_action_econ",))
_DDGI = _A("pgx.drug_drug_gene", "econ.research.drug_action_econ", ("econ.research.drug_action_econ",))
_DA_CAVEAT = ("Acting on the finding as the cited guideline describes, against not acting, per person who is prescribed the drug. "
              "See the CPIC guideline for this drug and phenotype (cpicpgx.org). Research model, shown beside its reason, in no evidence total")


def _wtp() -> float:
    from econ.parameters.params import value
    return float(value("wtp_per_qaly"))


def _da_applies(facts: RunFacts) -> Applicability:
    if _ugt1a1_pm(facts) or any(hit.decision for hit in _hits(facts).values()):
        return Applicability(True)
    return Applicability(False, "no priced drug-response finding in this genome: the engine prices no flag from it, and no poor-metabolizer "
                                "UGT1A1 result is present")


def _ugt1a1_pm(facts: RunFacts) -> bool:
    return "irinotecan_dosing" in _hits(facts) and _code(facts, "UGT1A1") == "PM"


def _da_flag_rows(facts: RunFacts) -> list[ResearchRow]:
    """Each decision the engine already prices from this genotype, restated as the QALYs and dollars of acting against not acting. A restatement
    of the engine's own figure, so it is an alternative to that decision and counted in its row only."""
    from econ.research.drug_action_econ import production_flags
    flags = {f.decision: f for f in production_flags(facts.modeled_total, wtp=_wtp())}
    out = []
    for hit in _hits(facts).values():
        for d in hit.decisions:
            f = flags.get(d)
            if f is None or not f.nmb:
                continue
            mk, label = f"pgx:drug_action:{_slug(d)}", f"{hit.label.capitalize()}: acting against not acting"
            finding = f"{hit.phenotype} and {hit.label}" if hit.phenotype else f"{', '.join(hit.genes)} result and {hit.label}"
            details = (Detail("Finding", finding),
                       Detail("QALYs gained by acting", f"{f.dqaly:.4f}", (f.dqaly,)),
                       Detail("Dollars spent by acting", f"{exact_usd_text(f.dcost)[0]} (negative is a saving)"),
                       Detail("Inputs and uncertainty", "the engine's own inputs and ranges for this decision are in its row in section B"),
                       Detail("Action", GENERIC_ACTION + ". " + POINTER))
            out.append(_value(_DA, mk, label, NMB, status=CONDITIONAL, value=float(f.nmb), genes=hit.genes, alternative_to=d, details=details,
                              caveat=_DA_CAVEAT + f". The engine's own figure ({_SECTION_B}), restated and never counted again",
                              units="USD per person prescribed the drug (a value if exposed)", sources=tuple(f.sources),
                              display=(("caption", "value of acting against not acting, if the drug is prescribed"), ("value", exact_usd_text(f.nmb)[0]))))
    return out


TAI_TEXT = "Tai 2017, PMID 28437150: $24,770 per US adult neutropenia stay in 2012 dollars, restated"


def _ugt1a1_row(facts: RunFacts) -> list[ResearchRow]:
    from econ.research import drug_action_econ as D
    hit = _hits(facts)["irinotecan_dosing"]
    a, sc, ctx = D.ugt1a1_action_for_run()
    r, lo, hi = sc["base"], sc["low"], sc["high"]
    p = float(a.exposure.value) if a.exposure else None
    wtp = ctx["wtp"]
    inputs = "; ".join(f"{i.name} {i.value:g} ({i.source})" for i in (a.p_not_acting, a.p_acting, a.event_disutility, a.event_duration_days))
    details = (Detail("Finding", f"{hit.phenotype or 'UGT1A1 poor metabolizer'} and irinotecan"),
               Detail("Not acting", f"{r.qaly_not_acting:.5f} QALYs; {exact_usd_text(r.cost_not_acting)[0]} in expected event cost", (r.qaly_not_acting,)),
               Detail("Acting", f"{r.qaly_acting:.5f} QALYs; {exact_usd_text(r.cost_acting)[0]} in expected event cost and action cost", (r.qaly_acting,)),
               Detail("Difference", f"{r.dqaly:.5f} QALYs gained; {exact_usd_text(r.dcost)[0]} (negative is a saving); {exact_usd_text(r.nmb)[0]} net monetary "
                                    f"benefit at {exact_usd_text(wtp)[0]} per QALY and 3% discounting", (r.dqaly,)),
               Detail("Cited inputs", inputs),
               Detail("Cost of an episode", f"{exact_usd_text(a.event_cost_usd.value)[0]}: {a.event_cost_usd.source}; the high end {exact_usd_text(ctx['high_cost'])[0]}: {TAI_TEXT}"),
               Detail("Uncertainty", f"low {exact_usd_text(lo.nmb)[0]}: the chance with action at the exact upper bound {a.p_acting.high:.1%}; high {exact_usd_text(hi.nmb)[0]}: "
                                     f"the lower bound {a.p_acting.low:.1%} with the higher cost; the interval is calculated from 2 of 31 patients"),
               Detail("Chance the drug is prescribed", ("not formed" if p is None else
                      f"{p:.2%} over ten years, the program's labeled derived default (not a measurement); the expectation, ${r.nmb * p:,.2f}, "
                      "is in the calculated total only")),
               Detail("Limits", "; ".join(a.flags)),
               Detail("Action", GENERIC_ACTION + ". " + POINTER))
    caveat = (_DA_CAVEAT + ". Non-randomized effect against historical controls; the chance of a prescription is a labeled default. "
              "Beside it, the engine's evidence rules withhold a person-level value for this genotype")
    return [_value(_DA, "pgx:drug_action:ugt1a1_irinotecan", "UGT1A1 poor metabolizer and irinotecan: acting against not acting", NMB,
                   status=CONDITIONAL, value=r.nmb, low=lo.nmb, high=hi.nmb, genes=hit.genes, perspective=PAYER, details=details, caveat=caveat,
                   units="USD per person prescribed irinotecan (a value if prescribed)",
                   interval_kind="the exact binomial interval for the effect (2 of 31 patients) and the 2024 Medicare payment against the 2012 US hospital cost",
                   sources=("PMID 34998046", "PMID 18939982", "PMID 28437150"),
                   display=(("caption", "value of acting against not acting, if irinotecan is prescribed"), ("value", exact_usd_text(r.nmb)[0]),
                            ("interval", f"{exact_usd_text(lo.nmb)[0]} to {exact_usd_text(hi.nmb)[0]}")))]



def _da(facts: RunFacts, _b: Budget) -> list[ResearchRow]:
    return _da_flag_rows(facts) + (_ugt1a1_row(facts) if _ugt1a1_pm(facts) else [])


def _gap_applies(facts: RunFacts) -> Applicability:
    if _gap_hit(facts):
        return Applicability(True)
    return Applicability(False, "no CYP2C19 antidepressant finding in this genome")


def _gap_hit(facts: RunFacts) -> bool:
    words = ("citalopram", "escitalopram", "sertraline", "antidepress", "ssri")
    if any(str(f.get("gene")) == "CYP2C19" and any(w in str(f.get("drug")).lower() for w in words) for f in _actionable(facts)):
        return True
    return any("antidepressant_long_horizon" in (x.get("decisions") or ()) for x in (facts.modeled_total or {}).get("excluded") or ()
               if isinstance(x, dict))


def _gap(facts: RunFacts, _b: Budget) -> list[ResearchRow]:
    from econ.research.drug_action_econ import CYP2C19_ANTIDEPRESSANT_GAP
    reason = f"{CYP2C19_ANTIDEPRESSANT_GAP}. {POINTER}"
    r = _no(_DA_GAP, "pgx:drug_action:cyp2c19_antidepressant", "CYP2C19 and an antidepressant: acting against not acting", NOT_COMPUTED, reason,
            ("CYP2C19",), ("PMID 35819423",))
    return [dataclasses.replace(r, figures=_figs(reason))]


#: an inhibitor can only lower function, so only a normal, intermediate or poor result can be moved into, or deeper into, an actionable class
_DDGI_CODES = ("NM", "IM", "PM")


def _ddgi_applies(facts: RunFacts) -> Applicability:
    from econ.research.drug_action_econ import DDGI_TABLE
    if any(_code(facts, e.gene) in _DDGI_CODES for e in DDGI_TABLE):
        return Applicability(True)
    return Applicability(False, "no gene that a drug-drug-gene interaction in the table acts through has a normal, intermediate or poor result "
                                "in this genome, the only results an inhibitor can move toward or into an actionable class")


def _ddgi(facts: RunFacts, _b: Budget) -> list[ResearchRow]:
    from econ.research.drug_action_econ import DDGI_TABLE, ddgi_status
    priced = [d for lst in ("decisions", "conditional") for d in ((facts.modeled_total or {}).get(lst) or ()) if isinstance(d, dict)]
    keys = [str(d.get("decision") or "") for d in priced]
    out = []
    for e in DDGI_TABLE:
        code = _code(facts, e.gene)
        if code not in _DDGI_CODES:
            continue
        kind, reason, held = ddgi_status(e, code=code, priced_decisions=keys)
        mk, label = f"pgx:ddgi:{e.key}", f"{e.gene} and {e.drug} with {e.inhibitors}"
        reason = f"{reason}. A genotype alone fires this interaction (the run records no co-medication). {POINTER}"
        r = _no(_DDGI, mk, label, NOT_APPLICABLE if kind == "counted" else NOT_COMPUTED, reason, (e.gene,), e.citations)
        out.append(dataclasses.replace(r, figures=_figs(reason), alternative_to=held))
    return out


ADAPTERS = (
    Adapter(key=_R4.key, tier="research", title="Pharmacogenomic evidence searches (blocked pathways)", modules=_R4.modules,
            applies=_reaches(_r4_pathways, "this genome has no actionable phenotype on any of the eight pharmacogenomic "
                                           "pathways whose missing evidence was searched for"), compute=_r4),
    Adapter(key=_R6.key, tier="research", title="Pharmacogenomic two-arm conditional decision model", modules=_R6.modules,
            applies=_reaches(_r6_pathways, "this genome has no actionable phenotype for a gene-drug pair with registered "
                                           "decision parameters"), compute=_r6),
    Adapter(key=_R9.key, tier="research", title="Lifetime drug exposure, bracketed from annual evidence", modules=_R9.modules,
            applies=_reaches(_r9_pathways, "this genome has no actionable phenotype on a pathway whose lifetime drug exposure "
                                           "was reconstructed"), compute=_r9),
    Adapter(key=_R12.key, tier="research", title="Pharmacogenomic value from linked evidence", modules=_R12.modules,
            applies=_reaches(_r12_pathways, "this genome has no actionable phenotype on a pathway with a registered chain of "
                                            "parts"), compute=_r12),
    Adapter(key=_R14.key, tier="research", title="Pharmacogenomic outcome completeness", modules=_R14.modules,
            applies=_reaches(_r14_pathways, "this genome has no actionable phenotype on any of the six pharmacogenomic pathways "
                                            "whose outcomes are registered"), compute=_r14),
    Adapter(key=_R16.key, tier="research", title="Pharmacogenomic model selection", modules=_R16.modules,
            applies=_reaches(_r16_pathways, "this genome has no actionable phenotype on a pathway with a model to select"),
            compute=_r16),
    Adapter(key=_R22.key, tier="research", title="Clopidogrel medication context", modules=_R22.modules, applies=_r22_applies,
            compute=_r22),
    Adapter(key=_R23.key, tier="research", title="Pharmacogenomic triggers and reactive testing", modules=_R23.modules,
            applies=_reaches(_TRIGGER.keys, "this genome has no actionable phenotype on the abacavir, fluoropyrimidine, "
                                            "thiopurine or clopidogrel pathway"), compute=_r23),
    Adapter(key=_R24.key, tier="research", title="Phenotype frequency by ancestry", modules=_R24.modules, applies=_r24_applies,
            compute=_r24),
    Adapter(key=_R28.key, tier="research", title="Replacement testing: the avoided reactive assay", modules=_R28.modules,
            applies=_r28_applies, compute=_r28),
    Adapter(key=_R31.key, tier="research", title="Pharmacogenomic value ledger", modules=_R31.modules,
            applies=_reaches(_attribution_pathways, "this genome has no actionable phenotype on any of the four pharmacogenomic "
                                                    "pathways in the value ledger"), compute=_r31),
    Adapter(key=_R33.key, tier="research", title="Genotype-guided P2Y12 selection after ACS or PCI", modules=_R33.modules,
            applies=_clopidogrel_applies, compute=_r33),
    Adapter(key=_L6.key, tier="research", title="Pharmacogenomic drug options and exposure bounds", modules=_L6.modules,
            applies=_l6_applies, compute=_l6),
    Adapter(key=_R27.key, tier="research", title="CYP2C19 one-way sensitivity", modules=_R27.modules,
            applies=_clopidogrel_applies, compute=_r27),
    Adapter(key=_DA.key, tier="research", title="Acting against not acting on a drug-response finding", modules=_DA.modules,
            applies=_da_applies, compute=_da),
    Adapter(key=_DA_GAP.key, tier="research", title="Drug-response findings with no value: the missing input", modules=_DA_GAP.modules,
            applies=_gap_applies, compute=_gap),
    Adapter(key=_DDGI.key, tier="research", title="Drug-drug-gene interactions", modules=_DDGI.modules, applies=_ddgi_applies, compute=_ddgi),
)
