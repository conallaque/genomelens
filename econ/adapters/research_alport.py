# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""X-linked Alport syndrome (COL4A5): the engine's case result and the life-course research model, for a genome whose modeled
total prices the engine's Alport row; and the life-course libraries beside them (relatives, option value, population scaling).

Layer: L2 economics. Phase 9 family B3a. Five adapters:

- `alport.case_result` (R5, `econ/research/case_result.py`; its input record is checked first by
  `econ/lifecourse/case_input.py`): the one COL4A5 finding run again through the path the pipeline takes. The engine's own row,
  with its net benefit, is in section B; this row adds only what that row lacks: the cost per QALY gained (from the row's own two
  terms, by the engine's dominance rule) and the payer-timing table. Its ΔQALY, Δcost and net benefit must reproduce this run's
  row to the cent, or nothing is shown. The `*_2019` keys of the case result are legacy names: the engine restates the row once,
  from its 2022 cost year to the price year, with the index `rows.restate_usd` uses (the case result's own check ties the
  lifetime payer-timing row to the engine's incremental cost), so no figure is restated again. The adapter passes the run's
  identity (`RUN_IDENTITY`), so the case result asks no subprocess for a commit during a run.
- `alport.lifecourse` (R3, `econ/research/alport_lifecourse.py`, with the diagnosis timing, streams, counterfactual and PSA
  libraries): a second model of the same decision, so its rows are alternatives (`alternative_to`, economics report only). Its
  inputs have to be mapped from the engine's Alport parameters, which is project decision 4; until a reviewed mapping is installed
  (`LIFECOURSE_ROWS`) the row is "not computed" and says why.
- `alport.relatives` (L7, `econ/lifecourse/family_ledger.py`): the relatives' value, another beneficiary, never added to the
  person's value and never on the main report (a relative's value is not this person's economic value; project decision 1).
- `alport.option_value` (L8, `econ/lifecourse/option_value.py`): a value deferred to the age an action starts needs three
  probabilities no run records, so it is "not computed" wherever the engine defers a decision, naming them.
- `alport.population` (L9, `econ/lifecourse/population.py`): population scaling has no value for one person, so it is listed
  with the models that cannot apply to any genome (scope "model"), once the module has refused a program value without its
  population inputs.

APPLICABILITY (R5 and R3). A COL4A5 pathogenic or likely pathogenic finding (the autosomal Alport genes COL4A3 and COL4A4 are
refused with their own reason), in a person whose sex is resolved as male, called hemizygous; then an age observed for this person
(`person_inputs`: an age that is a model default, or one stated for the run, is not observed, and each says so); then the engine's
Alport row in the modeled total, priced at that age (an age the engine refuses, at or after the assumed usual-care start of 15,
gives the engine's own reason). The engine values the decision per identified carrier; the cost of finding the variant and any
value to relatives are in neither model.
"""
from __future__ import annotations

from collections.abc import Callable, Mapping, Sequence
from typing import Any

from econ.adapters.facts import RunFacts
from econ.adapters.rows import (
    COMPUTED,
    COST,
    NOT_APPLICABLE,
    NOT_COMPUTED,
    PAYER,
    RELATIVES,
    RESEARCH_CAVEAT,
    STATE,
    Adapter,
    Applicability,
    Budget,
    Detail,
    ResearchRow,
    exact_usd_text,
    grade,
    no_value_row,
    price_year,
    usd_text,
)

#: the engine's Alport row (`modeled_total`'s carrier value, keyed by its `decision`), which every row here names
PATHWAY_KEY = "carrier_xl_alport_early_raas"
GENE = "COL4A5"
#: the autosomal Alport genes, refused with their own reason
AUTOSOMAL_GENES = ("COL4A3", "COL4A4")

CASE_MODULES = ("econ.research.case_result", "econ.lifecourse.case_input")
LIFECOURSE_MODULES = ("econ.research.alport_lifecourse", "econ.lifecourse.diagnosis_timing", "econ.lifecourse.streams",
                      "econ.lifecourse.counterfactual", "econ.lifecourse.uncertainty")
RELATIVES_MODULES = ("econ.lifecourse.family_ledger",)
OPTION_MODULES = ("econ.lifecourse.option_value",)
POPULATION_MODULES = ("econ.lifecourse.population",)
#: every econ module this family calls, libraries included (`tests/structure/test_econ_reach_coverage.py` reads it)
MODULES = (
    "econ.research.alport_lifecourse",
    "econ.research.case_result",
    "econ.lifecourse.case_input",
    "econ.lifecourse.counterfactual",
    "econ.lifecourse.diagnosis_timing",
    "econ.lifecourse.family_ledger",
    "econ.lifecourse.option_value",
    "econ.lifecourse.population",
    "econ.lifecourse.streams",
    "econ.lifecourse.uncertainty",
)

#: What the case result records as the engine's identity inside a run. Its default asks git (a subprocess) for the commit and
#: the state of the working tree; inside a run the report's own build line ("GENOMELENS-BUILD: <commit>[+dirty] <time>") already
#: records both, so the adapter passes this instead and no subprocess runs. The tools that build case results keep the default.
RUN_IDENTITY: Mapping[str, Any] = {
    "commit": "recorded by this run's build line",
    "working_tree": "recorded by this run's build line",
    "reproducible": None,
    "note": ("a case result computed inside a run: the run's report carries the build line naming the commit and whether "
             "the working tree was modified; the case result does not ask git again"),
}

#: The life-course rows once project decision 4 (the mapping of the engine's Alport parameters to the life-course inputs, and the
#: probabilistic analysis over them) is installed: `(facts, budget, production row) -> rows`. None until then, and the
#: life-course row is "not computed" with `MAPPING_PENDING` as its reason.
LIFECOURSE_ROWS: Callable[[RunFacts, Budget, Mapping[str, Any]], list[ResearchRow]] | None = None
MAPPING_PENDING = ("the mapping of the engine's Alport inputs to this model's inputs, and the probabilistic analysis over them, "
                   "await the owner's review (decision 4), so no figure from this model is shown")

_CASE_KEY, _LIFE_KEY = "alport.case_result", "alport.lifecourse"
_REL_KEY, _OPT_KEY, _POP_KEY = "alport.relatives", "alport.option_value", "alport.population"
_CASE_LABEL = "X-linked Alport (COL4A5): cost per QALY gained and payer timing, from the engine's own row"
_LIFE_LABEL = "X-linked Alport (COL4A5): life-course research model (an alternative to the engine's model)"
_REL_LABEL = "Value to relatives (another beneficiary), kept apart"
_OPT_LABEL = "Option value of a finding whose action starts at a later age"
_POP_LABEL = "Screening-program value and budget impact (population scaling)"


# ── the gates ────────────────────────────────────────────────────────────────────────────────────────────────────────────

def _plp(sig: Any) -> bool:
    """A pathogenic or likely pathogenic classification (a conflicting, uncertain or benign one is not)."""
    s = str(sig or "").lower().replace("_", " ")
    return "pathogenic" in s and not any(w in s for w in ("conflicting", "uncertain", "benign"))


def _sig(f: Mapping[str, Any]) -> str:
    return str(f.get("significance") or f.get("sig") or "")


def _findings(facts: RunFacts, gene: str) -> list[Mapping[str, Any]]:
    return [f for f in facts.clinical_findings if isinstance(f, Mapping) and str(f.get("gene") or "").upper() == gene
            and _plp(_sig(f))]


def _col4a5(facts: RunFacts) -> Mapping[str, Any] | None:
    """The genome's COL4A5 P/LP finding, a hemizygous call first."""
    hits = _findings(facts, GENE)
    hits.sort(key=lambda f: f.get("xl_state") != "male_hemizygous")
    return hits[0] if hits else None


def _male(facts: RunFacts) -> bool:
    return str(facts.sex or "").strip().lower().startswith("m")


_XL_WORDS = {"male_heterozygous_discordant": "heterozygous in a male (discordant: a male has one X chromosome)",
             "female_heterozygous": "heterozygous (a woman)"}


def _applies(facts: RunFacts) -> Applicability:
    """The genotype gates, in order: the gene (autosomal Alport refused apart), the sex, the hemizygous call."""
    f = _col4a5(facts)
    if f is None:
        auto = [g for g in AUTOSOMAL_GENES if _findings(facts, g)]
        if auto:
            return Applicability(False, f"autosomal Alport ({' and '.join(auto)}) is not covered: these models value X-linked "
                                        "Alport (COL4A5) in a hemizygous male only")
        return Applicability(False, "this genome has no COL4A5 pathogenic or likely pathogenic finding: these models value "
                                    "X-linked Alport in a hemizygous male only")
    if not _male(facts):
        return Applicability(False, "the person's sex is not resolved as male from this input: these models value a "
                                    "hemizygous male (the engine computes no value for a woman)")
    state = str(f.get("xl_state") or "")
    if state != "male_hemizygous":
        return Applicability(False, f"the COL4A5 call is {_XL_WORDS.get(state, 'not read as hemizygous')}: these models "
                                    "value a hemizygous male only")
    return Applicability(True)


def _production_row(mt: Mapping[str, Any]) -> Mapping[str, Any] | None:
    for lst in ("decisions", "conditional", "alternatives", "held_values"):
        for r in mt.get(lst) or ():
            if isinstance(r, Mapping) and r.get("decision") == PATHWAY_KEY:
                return r
    return None


def _engine_exclusion(mt: Mapping[str, Any]) -> str:
    """The engine's own reason for excluding this genome's COL4A5 finding, or ""."""
    for e in mt.get("excluded") or ():
        if (isinstance(e, Mapping) and str(e.get("code") or "").startswith("EXCL_")
                and (GENE in (e.get("genes") or ()) or GENE in str(e.get("label") or ""))):
            return str(e.get("reason") or "").strip().rstrip(".")
    return ""


def _gate(facts: RunFacts) -> tuple[str, str, Mapping[str, Any] | None]:
    """(status, reason, the engine's row) after the genotype gates: the person's observed age first, then the engine's row
    priced at that age. The row is None, with a status and reason, when either gate fails."""
    if facts.age is None or not facts.age_is_observation:
        stated = facts.age is not None and str(facts.age_source or "") not in ("", "model_default", "unknown")
        return NOT_COMPUTED, (("the run's age is stated for the run, not observed for this person" if stated else
                               "no age was supplied for this person")
                              + ": the value depends on the age at identification, so it is not computed"), None
    row = _production_row(facts.modeled_total)
    if row is None:
        why = _engine_exclusion(facts.modeled_total)
        return NOT_APPLICABLE, ("the engine prices no X-linked Alport row for this genome"
                                + (f", in its own words: {why[:1].lower() + why[1:]}" if why else "")), None
    priced_at = row.get("age_at_identification")
    if priced_at is None or abs(float(priced_at) - float(facts.age)) > 1e-9:
        return NOT_COMPUTED, ("the engine's Alport row is priced at another age than the run's observed age, so neither "
                              "model is run against it"), None
    return COMPUTED, "", row


def _none(key: str, label: str, status: str, reason: str, modules: Sequence[str], *, scope: str = "") -> ResearchRow:
    return no_value_row(adapter=key, source_module=modules[0], model_key=key, label=label, status=status, reason=reason,
                        modules=modules, modules_used=modules, genes=(GENE,), scope=scope)


# ── R5: the case result through the production engine ───────────────────────────────────────────────────────────────────

def _case_input(facts: RunFacts, f: Mapping[str, Any]) -> dict[str, Any]:
    """The finding as the life-course input record (`case_input.FIELDS`): only what the run read, nothing defaulted."""
    sig = _sig(f).lower().replace("_", " ")
    rec = {"case_id": "this-run", "finding_type": "monogenic_variant", "age_years": float(facts.age or 0.0), "sex": "male",
           "sex_source": "inferred_from_genotype", "gene": GENE, "zygosity": "hemizygous",
           "classification": "likely_pathogenic" if sig.startswith("likely") else "pathogenic",
           "classification_source": "ClinVar", "condition": str(f.get("condition") or "").replace("_", " "),
           "inheritance": "XL", "current_medications": list(facts.current_drugs)}
    if facts.build:
        rec["genome_build"] = facts.build
    return rec


def _stars(f: Mapping[str, Any]) -> int | None:
    s = f.get("stars")
    return int(s) if isinstance(s, int | float) and not isinstance(s, bool) and int(s) in range(5) else None


def _reproduces(out: Mapping[str, Any], prow: Mapping[str, Any]) -> str:
    """Why the case result's engine row differs from this run's row (ΔQALY, Δcost or net benefit, to the cent), or why one of its
    own checks failed, or ""."""
    h, ph = out.get("headline") or {}, prow.get("health") or {}
    pairs = (("incremental QALYs", h.get("incremental_qaly"), ph.get("dqaly"), 1e-9),
             ("incremental cost", h.get("incremental_cost_2019"), ph.get("dcost_2019"), 0.005),
             ("net benefit", h.get("nmb"), prow.get("nmb"), 0.005))
    off = [name for name, a, b, tol in pairs if a is None or b is None or abs(float(a) - float(b)) > tol]
    failed = [str(c.get("name")) for c in out.get("checks") or () if not c.get("ok")]
    if off:
        return (f"the case result's engine row does not reproduce this run's row to the cent ({', '.join(off)}), so neither "
                "its ratio nor its payer timing is shown")
    if failed:
        return f"the case result's own check failed ({'; '.join(failed)}), so nothing from it is shown"
    return ""


def _ratio_text(icer: Mapping[str, Any]) -> tuple[str, tuple[float, ...]]:
    """The cost per QALY gained as shown (at the precision its uncertainty allows), or the quadrant's words where no ratio means
    anything (the engine's dominance rule)."""
    if icer.get("icer") is None:
        return str(icer.get("meaning") or "no ratio is defined"), ()
    text, fig = usd_text(float(icer["icer"]))
    if icer.get("quadrant") == "SAVING_PER_QALY_LOST":
        return f"{text} saved per QALY lost", (fig,)
    return f"{text} per QALY gained", (fig,)


def _timing_details(pt: Mapping[str, Any]) -> list[Detail]:
    out = []
    for r in pt.get("rows") or ():
        (d, fd), (u, fu) = exact_usd_text(float(r["discounted_2019"])), exact_usd_text(float(r["undiscounted_2019"]))
        out.append(Detail("Payer timing", f"{r['label']}: {d} discounted; {u} undiscounted", (fd, fu)))
    return out


def _case_row(out: Mapping[str, Any], prow: Mapping[str, Any]) -> ResearchRow:
    h = out["headline"]
    icer, pt = h["icer"], out["payer_timing"]
    shown, ratio_figs = _ratio_text(icer)
    dc, fdc = exact_usd_text(float(h["incremental_cost_2019"]))
    dq = float(h["incremental_qaly"])
    terms = Detail("Terms", f"incremental QALYs {dq:.3f} and incremental cost {dc} per identified carrier (the engine's own "
                            "terms, with the one-time counseling visit); " + str(icer.get("meaning") or ""), (dq, fdc))
    conv = Detail("Payer timing, how to read it",
                  "the cumulative health-care spending difference, earlier identification and blockade minus usual care, "
                  "from the age at identification; positive is more spending with the earlier start. Discounted: present "
                  "value at 3% a year, the convention the net benefit uses; undiscounted: the same annual flows in constant "
                  f"{price_year()} dollars, a budget-year view. Both include the counseling visit in year 0. These are "
                  "modeled spending differences, not savings and not a payer guarantee.", (3.0,))
    unc = Detail("Uncertainty", "no probability interval is reported: the case result establishes none, because the age usual "
                                "care starts treatment, the shape of the time to proteinuria and the carry-over of the effect "
                                "are assumptions with no source distribution; the engine's row in section B shows its range "
                                "across readings")
    details = (terms, *_timing_details(pt), conv, unc)
    g = grade(PATHWAY_KEY)
    caveat = (f"{RESEARCH_CAVEAT} The engine's own row for this finding, with its net benefit, is in section B; this row adds "
              "only what that row lacks: the cost per QALY gained, from the same two terms, and the payer-timing table. "
              + str(icer.get("scope_note") or ""))
    return ResearchRow(
        adapter=_CASE_KEY, source_module="econ.research.case_result", model_key="research:alport_case_result",
        decision_key=PATHWAY_KEY, label=_CASE_LABEL, genes=(GENE,), quantity=COST, status=COMPUTED,
        units="USD per QALY gained; cumulative spending differences in USD", price_year=price_year(), perspective=PAYER,
        caveat=caveat,
        basis=("the engine's decision row for this finding, run again through the path the pipeline takes and checked against "
               "this run's row to the cent; the ratio by the engine's cost-effectiveness rule"),
        sources=tuple(str(s) for s in (prow.get("sources") or ())[:4]), model_grade=g["line"], model_grade_level=g["level"],
        main_report=False, modules=CASE_MODULES, modules_used=CASE_MODULES, details=details,
        display=(("caption", "cost per QALY gained (the engine's incremental cost over its incremental QALYs)"),
                 ("value", shown)),
        figures=(*ratio_figs, *(x for d in details for x in d.figures)))


def _case_compute(facts: RunFacts, _budget: Budget) -> list[ResearchRow]:
    status, why, prow = _gate(facts)
    if prow is None:
        return [_none(_CASE_KEY, _CASE_LABEL, status, why, CASE_MODULES)]
    from econ.lifecourse import case_input as ci
    from econ.research import case_result as cr
    f = _col4a5(facts) or {}
    try:
        case = ci.validate_case(_case_input(facts, f))
        ci.require(case, "age_years", "sex", "zygosity", model="the case result")
        rec = cr.CaseRecord(label="this run", gene=GENE, sex="male", age=float(case["age_years"]), zygosity="hemizygous",
                            classification=_sig(f), review_stars=_stars(f), current_medications=tuple(facts.current_drugs))
    except (ci.CaseError, cr.RecordError) as e:
        return [_none(_CASE_KEY, _CASE_LABEL, NOT_COMPUTED, f"the input record was refused: {e}", CASE_MODULES)]
    out = cr.run_case(rec, identity=dict(RUN_IDENTITY))
    if out.get("status") != "computed":
        return [_none(_CASE_KEY, _CASE_LABEL, NOT_COMPUTED, str(out.get("reason") or "the case result computed no value"),
                      CASE_MODULES)]
    off = _reproduces(out, prow)
    if off:
        return [_none(_CASE_KEY, _CASE_LABEL, NOT_COMPUTED, off, CASE_MODULES)]
    return [_case_row(out, prow)]


# ── R3: the life-course research model ───────────────────────────────────────────────────────────────────────────────────

def _lifecourse_compute(facts: RunFacts, budget: Budget) -> list[ResearchRow]:
    status, why, prow = _gate(facts)
    if prow is None:
        return [_none(_LIFE_KEY, _LIFE_LABEL, status, why, LIFECOURSE_MODULES)]
    if LIFECOURSE_ROWS is None:
        return [_none(_LIFE_KEY, _LIFE_LABEL, NOT_COMPUTED, MAPPING_PENDING, LIFECOURSE_MODULES)]
    return LIFECOURSE_ROWS(facts, budget, prow)


# ── L7, L8, L9 ───────────────────────────────────────────────────────────────────────────────────────────────────────────

def _relatives_rows(mt: Mapping[str, Any]) -> list[Mapping[str, Any]]:
    return [r for r in mt.get("other_beneficiaries") or () if isinstance(r, Mapping)]


def _relatives_applies(facts: RunFacts) -> Applicability:
    if _relatives_rows(facts.modeled_total):
        return Applicability(True)
    alport = ("; for X-linked Alport the engine computes no relatives' value, nor any value for a heterozygous woman"
              if _col4a5(facts) is not None else "")
    return Applicability(False, "the engine values no relatives for this genome's findings (no cascade row), so the relatives' "
                                f"ledger has nothing to keep apart{alport}")


def _labels(rows: Sequence[Mapping[str, Any]], key: str) -> str:
    text = "; ".join(str(r.get("label") or r.get(key) or "a finding") for r in rows[:3])
    return text + (f" and {len(rows) - 3} more" if len(rows) > 3 else "")


def _words(names: Sequence[str], plain: Mapping[str, str]) -> str:
    """Field names as a reader reads them ("a, b and c"): a name with no plain words of its own is spelled out, never printed as
    a key."""
    w = [plain.get(n) or n.removeprefix("p_").replace("_", " ") for n in names]
    return w[0] if len(w) == 1 else ", ".join(w[:-1]) + " and " + w[-1]


#: the links of a relatives' group the ledger needs before it prices the group (`family_ledger.RelativeGroup`), in plain words
_LEDGER_LINKS = {"n": "how many relatives there are", "p_carrier": "each relative's chance of carrying the variant",
                 "p_tested": "the chance each is tested", "value_per_identified": "the value of finding a carrier"}


def _relatives_compute(facts: RunFacts, _budget: Budget) -> list[ResearchRow]:
    """The relatives' ledger for this genome: the engine's relatives' rows give none of the ledger's links apart (each is the
    whole cascade per carrier identified, from its source model), so no group is priced; the ledger built from the groups that
    are (none) says it adds nothing to the person's value, and the row says so. It never repeats the engine's figures."""
    import dataclasses

    from econ.lifecourse import family_ledger as fl
    from econ.parameters.params import value
    rows = _relatives_rows(facts.modeled_total)
    links = [f.name for f in dataclasses.fields(fl.RelativeGroup) if f.name in _LEDGER_LINKS]
    ledger = fl.family_ledger("this genome", [], rate=float(value("discount_rate")))
    common: dict[str, Any] = {"adapter": _REL_KEY, "source_module": RELATIVES_MODULES[0], "model_key": _REL_KEY,
                              "label": _REL_LABEL, "quantity": STATE, "status": NOT_COMPUTED, "perspective": RELATIVES,
                              "modules": RELATIVES_MODULES, "modules_used": RELATIVES_MODULES,
                              "display": (("value", "not computed"),)}
    if ledger.get("added_to_index_nmb") is not False or ledger.get("groups_quantified"):
        return [ResearchRow(**common, reason="the relatives' ledger did not keep the relatives' value apart from the person's, "
                                             "so nothing from it is shown")]
    reason = (f"the engine values the relatives of this genome's findings in section B ({_labels(rows, 'key')}), each row as "
              "the whole cascade per carrier identified, from its source model. The relatives' ledger prices a group only from "
              f"{_words(links, _LEDGER_LINKS)}, and those rows give none of the {len(links)} apart, so it prices no group, adds "
              f"no value and repeats none. A relative's value is not this person's: it belongs to the {ledger['beneficiary']}, "
              "and nothing is added to the person's value.")
    return [ResearchRow(**common, reason=reason)]


def _deferred(mt: Mapping[str, Any]) -> list[Mapping[str, Any]]:
    """The findings the engine defers for a child to the age the guideline starts the action (an adult intervention)."""
    from econ.totals.modeled_total import CODE_PEDIATRIC, EXCL_PEDIATRIC_DEFERRED
    return [e for e in mt.get("excluded") or () if isinstance(e, Mapping) and e.get("code") == CODE_PEDIATRIC
            and e.get("reason") == EXCL_PEDIATRIC_DEFERRED]


def _option_applies(facts: RunFacts) -> Applicability:
    if _deferred(facts.modeled_total):
        return Applicability(True)
    return Applicability(False, "no decision for this genome waits for a later age: the option-value model values an action "
                                "that becomes possible only at a later age (adult surveillance for a finding in a child, for "
                                "example), and the engine defers none here")


#: the probabilities the option-value model needs (`option_value.deferred_option_value`), in plain words
_OPTION_PROBABILITIES = {"p_information_retained": "the chance the result is still held at the age the action starts",
                         "p_acted_on": "the chance it is acted on then",
                         "p_identified_otherwise": "the chance it would have been learned another way by then"}
_NUMBER_WORDS = {1: "one", 2: "two", 3: "three", 4: "four", 5: "five"}


def _option_compute(facts: RunFacts, _budget: Budget) -> list[ResearchRow]:
    """Not computed, naming the probabilities the module itself asks for (read from its signature, so a probability it adds
    later is named too): no run records them and no source gives them."""
    import inspect

    from econ.lifecourse import option_value as ov
    found = _deferred(facts.modeled_total)
    needed = [p for p in inspect.signature(ov.deferred_option_value).parameters if p.startswith("p_")]
    count = _NUMBER_WORDS.get(len(needed), str(len(needed)))
    reason = (f"the engine defers {_labels(found, 'code')} to the age the guideline starts the action. A value deferred to that "
              f"age (an option value only, never a realized one) needs {count} probabilities that no run records and no source "
              f"gives: {_words(needed, _OPTION_PROBABILITIES)}. So no option value is computed.")
    return [no_value_row(adapter=_OPT_KEY, source_module=OPTION_MODULES[0], model_key=_OPT_KEY, label=_OPT_LABEL,
                         status=NOT_COMPUTED, reason=reason, modules=OPTION_MODULES, modules_used=OPTION_MODULES)]


POPULATION_REASON = ("population-level; not a personal value. It scales the value of one identified case to a screening program, "
                     "from the eligible population, the uptake of testing, the actionable yield, the value per actionable "
                     "finding and the test cost: these describe a program, not a person, and with none of them supplied it "
                     "refuses, as it should, so it applies to no single genome")


def _population_applies(_facts: RunFacts) -> Applicability:
    """Never for one person (scope "model"), once the module itself has refused a program value without its population inputs.
    Listed with the models that cannot apply to any genome, not as a model note: the model-notes list belongs to the notes that
    describe a model behind one genome's row (the pediatric family's)."""
    from econ.lifecourse import population as pop
    try:
        pop.program_value(pop.ProgramInputs())
    except pop.PopulationScalingError:
        return Applicability(False, POPULATION_REASON, scope="model")
    return Applicability(True)


def _population_compute(_facts: RunFacts, _budget: Budget) -> list[ResearchRow]:
    """Reached only when the module priced a program from no inputs at all, which it must refuse: shown as that, never a value."""
    return [no_value_row(adapter=_POP_KEY, source_module=POPULATION_MODULES[0], model_key=_POP_KEY, label=_POP_LABEL,
                         status=NOT_COMPUTED, modules=POPULATION_MODULES, modules_used=POPULATION_MODULES,
                         reason="the population model returned a program value without its population inputs; it is not shown")]


ADAPTERS = (
    Adapter(key=_CASE_KEY, tier="research", title=_CASE_LABEL, modules=CASE_MODULES, applies=_applies,
            compute=_case_compute),
    Adapter(key=_LIFE_KEY, tier="research", title=_LIFE_LABEL, modules=LIFECOURSE_MODULES, applies=_applies,
            compute=_lifecourse_compute, heavy=True),
    Adapter(key=_REL_KEY, tier="research", title=_REL_LABEL, modules=RELATIVES_MODULES, applies=_relatives_applies,
            compute=_relatives_compute),
    Adapter(key=_OPT_KEY, tier="research", title=_OPT_LABEL, modules=OPTION_MODULES, applies=_option_applies,
            compute=_option_compute),
    Adapter(key=_POP_KEY, tier="research", title=_POP_LABEL, modules=POPULATION_MODULES, applies=_population_applies,
            compute=_population_compute),
)
