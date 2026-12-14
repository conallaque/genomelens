# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""What GenomeLens calculates for each finding of the read-level scans, beside the reason no published anchor supports it. 2026-11-08, decision D-041.

PROJECT, 2026-11-08: "i want the calculated results to show up", in reply to decision D-040's "no benefit is priced, because none has a reviewed anchor". It applies
his standing rule (2026-10-21, restated 2026-10-31): wherever a result is held or not clinically supported, compute it from the data and show the number beside
the caveat, never in place of it and never in the evidence-supported total.

ONE ENTRY PER VALUED QUESTION, in the projected-value vocabulary (econ/totals/projected_value: the same states, labels and layout), so the appraisal tables,
the assumptions log and the projected personal total treat these findings exactly as every other uncounted finding:
  * a decision with an action and sourced inputs (data/econ/read_finding_values.json) is valued by the engine's own per-finding arithmetic
    (value_of_information._finding_nmb), every input listed with its source; no generic default reaches it (a missing input raises);
  * avoiding a drug (MT-RNR1 and aminoglycosides) is CONDITIONAL: the value if the drug is prescribed, times the sourced chance it is;
  * a clone of clonal hematopoiesis is a coronary risk enhancer valued by the CAD polygenic score's own statin decision (modeled_total.CAD_IN_BAND),
    gated on the person's measured risk the same way; where that decision already fires, the clone adds nothing (COUNTED_ELSEWHERE);
  * a repeat call the reads cannot establish (low confidence) is CALL_NOT_ESTABLISHED: the figure is shown if the call is right, never summed;
  * a condition no treatment changes is a sound zero to the person (COMPUTED_ZERO); its value to a prospective child is a separate REPRODUCTIVE entry,
    shown and never in the personal total.
Nothing here changes the evidence-supported total, the modeled total or any headline.
"""
from __future__ import annotations

import json
from collections.abc import Mapping
from functools import lru_cache
from pathlib import Path
from typing import Any

from core import provenance_labels as pl
from econ.totals import projected_value as pv

DATA = Path(__file__).resolve().parents[2] / "data" / "econ" / "read_finding_values.json"
CATEGORY = "From your reads"


@lru_cache(maxsize=1)
def _data() -> dict:
    return json.loads(DATA.read_text(encoding="utf-8"))


def _wtp() -> float:
    from econ.parameters.params import value
    return float(value("wtp_per_qaly"))


def _rate() -> float:
    from econ.parameters.params import value
    return float(value("discount_rate"))


def _in(dec: dict, name: str) -> dict:
    x = (dec.get("inputs") or {}).get(name)
    if not x or x.get("value") is None:
        raise ValueError(f"read-scan decision {dec.get('label')!r} has no sourced {name}; an input is never filled by a default")
    return x


def _restated(x: dict) -> float:
    """A money input in the price year (decision D-038): stated in its own year, restated once."""
    from econ.parameters.currency import usd
    return usd(float(x["value"]), int(x["price_year"])) if x.get("price_year") else float(x["value"])


def _cite(x: dict) -> str:
    return str(x.get("source") or "")


def nmb_terms(dec: dict) -> dict:
    """The decision's net monetary benefit by the engine's own per-finding arithmetic (value_of_information._finding_nmb): the chance of the event times the
    effect of acting, times the QALYs (at the threshold) and the cost it averts (at the marginal-cost share), discounted over the horizon, less the cost of
    acting. Every term is a sourced input of the decision; none falls back to a generic default."""
    from econ.voi.value_of_information import _finding_nmb
    p, rrr, q = (float(_in(dec, k)["value"]) for k in ("p_event", "rrr", "qaly"))
    cost, interv = _restated(_in(dec, "cost")), _restated(_in(dec, "intervention"))
    f = {"kind": "disease", "label": dec.get("label"), "p_event": p, "rrr": rrr, "qaly": q, "coi_key": f"read_scan:{dec.get('key')}",
         "intervention": interv, **({"horizon": dec["horizon"]} if dec.get("horizon") else {})}
    nmb, dcost, dqaly, iv = _finding_nmb(f, _wtp(), _rate(), registry_draw={"p_event": p, "rrr": rrr, "qaly": q, "coi": cost})
    names = {"p_event": "chance of the event", "rrr": "effect of acting (relative reduction)", "qaly": "QALYs lost per event",
             "cost": "cost of the event (USD, price year)", "intervention": "cost of acting (USD, price year)"}
    inputs = {names[k]: round(v, 6) for k, v in (("p_event", p), ("rrr", rrr), ("qaly", q), ("cost", cost), ("intervention", interv))}
    if dec.get("horizon"):
        inputs["horizon (years)"] = dec["horizon"]
    return {"net": round(nmb, 2), "dqaly": round(dqaly, 5), "dcost_averted": round(dcost, 2), "intervention": round(iv, 2), "inputs": inputs,
            "sources": sorted({_cite(x) for x in (dec.get("inputs") or {}).values() if _cite(x)})}


def _base(finding: str, gene: str, why: str, scan: str) -> dict:
    return {"finding": finding, "gene": gene, "category": CATEGORY, "why": why, "scan": scan, "label": pv.PROJECTED_LABEL, "projected_value": None,
            "projected_terms": None, "assumptions": [], "source": "", "pointer": "", "sound_value": None, "sound_text": pv.NOT_COMPUTED,
            "read_scan": True}


def _valued(base: dict, dec: dict, state: str, extra=()) -> dict:
    t = nmb_terms(dec)
    e = {**base, "state": state, "projected_value": t["net"], "projected_terms": {"inputs": t["inputs"], "net": t["net"]},
         "assumptions": list(extra) + list(dec.get("assumptions") or ()), "source": "; ".join(t["sources"]), "decision": dec.get("key", "")}
    return _unsummed(e, dec)


def _decision(key: str, person: dict | None = None) -> dict:
    """A decision's inputs for this person: a lifelong per-year loss and cost become discounted lifetime figures over the person's own survival (the SSA
    period life table, econ.lifetime.survival), and an age- or sex-banded input takes the person's band. An age or sex the run did not observe is a
    labeled assumption, never silent."""
    d = dict(_data()["decisions"][key])
    if d.get("transfer_from"):           # a condition valued with another condition's inputs, labeled as a transfer
        base = _data()["decisions"][d["transfer_from"]]
        d = {**base, **d, "inputs": {**base.get("inputs", {}), **d.get("inputs", {})},
             "assumptions": list(d.get("assumptions") or ()) + list(base.get("assumptions") or ())}
    d["key"] = key
    ins = {k: dict(v) for k, v in (d.get("inputs") or {}).items()}
    asm = list(d.get("assumptions") or ())
    person = person or {}
    age = person.get("age")
    d["age_assumed"] = age is None
    if age is None:             # the engine fails closed on age: a figure at an assumed age is shown, never summed (see _unsummed)
        age = float(_data()["_defaults"]["age"])
        asm.append(f"age not observed: {age:g} assumed for the years of life and the age-banded chances, so the figure is shown and not summed")
    elif str(((person.get("age_attribute") or {}).get("provenance")) or "") == "stated_assumption":
        asm.append(f"age {float(age):g} is an assumption stated for this run, not observed")
    sx = str(person.get("sex") or "").lower()
    sexes = ["Male"] if sx.startswith("m") else ["Female"] if sx.startswith("f") else ["Male", "Female"]
    if len(sexes) == 2 and any(k in ins for k in ("qaly_per_year", "cost_per_year", "p_event_by_sex")):
        asm.append("sex not observed: the male and female figures averaged")
    if "qaly_per_year" in ins or "cost_per_year" in ins:
        from econ.lifetime.survival import life_years, survival_curve
        ly = sum(life_years(survival_curve(int(age), s_), _rate()) for s_ in sexes) / len(sexes)
        d["life_years"] = round(ly, 3)
        if "qaly_per_year" in ins:
            q = ins.pop("qaly_per_year")
            ins["qaly"] = {**q, "value": round(float(q["value"]) * ly, 5),
                           "source": f"{q['source']}; times {ly:.2f} discounted life-years at age {age:g} (SSA period life table 2023, 3%)"}
        if "cost_per_year" in ins:
            c = ins.pop("cost_per_year")
            one = ins.pop("cost_one_time", None)
            if one and int(one["price_year"]) != int(c["price_year"]):
                raise ValueError(f"{key}: the one-time and yearly costs are stated in different price years")
            v = float(c["value"]) * ly + (float(one["value"]) if one else 0.0)
            ins["cost"] = {"value": round(v, 2), "price_year": c["price_year"],
                           "source": "; ".join(dict.fromkeys(x["source"] for x in (one, c) if x))
                           + f"; {'one-time cost plus ' if one else ''}yearly cost times {ly:.2f} discounted life-years"}
    if "p_event_by_sex" in ins:
        b = ins.pop("p_event_by_sex")
        ins["p_event"] = {**b, "value": round(sum(float(b["value"][s_]) for s_ in sexes) / len(sexes), 6)}
    if "onset_share_after_age" in ins and "p_event" in ins:          # most of a lifetime risk has passed by this age
        o = ins.pop("onset_share_after_age")
        if float(age) >= float(o["value"]["age"]):
            pe = ins["p_event"]
            ins["p_event"] = {**pe, "value": round(float(pe["value"]) * float(o["value"]["share_after"]), 6),
                              "source": f"{pe['source']}; times {o['value']['share_after']:g}, the share of vision loss that begins after "
                                        f"{o['value']['age']:g} ({o['source']})"}
            asm.append(f"at age {age:g}, only the share of the lifetime risk that begins after {o['value']['age']:g} is counted")
    if "p_context_by_age" in ins:
        b = ins.pop("p_context_by_age")
        ins["p_context"] = {**b, "value": next(float(v) for lo, hi, v in b["value"] if lo <= float(age) < hi)}
    if person.get("_fmr1_p"):
        ins["p_event"] = person["_fmr1_p"]
        for k in ("p_full_mutation_by_size", "p_affected_given_full_mutation_and_inherited"):
            ins.pop(k, None)
    if d.get("kind") == "reproductive":
        _child(d, ins, person)
    d["inputs"], d["assumptions"] = ins, asm
    return d


def _child(d: dict, ins: dict, person: dict) -> None:
    """A prospective child's discounted lifetime loss for a dominant or X-linked condition, per planned pregnancy, in the engine's per-finding terms:
    the chance the child is affected, the share of informed carriers who use preimplantation or prenatal testing (the effect of acting), the QALYs and
    health-care cost of the condition from its onset age for its duration (discounted from birth over the SSA period life table), and the testing cost
    paid by every carrier who uses it."""
    from econ.lifetime.mortality import qx_for_age
    onset, dur = float(ins.pop("onset_age")["value"]), float(ins.pop("years_ill")["value"])
    u_ill, u_norm = float(ins.pop("utility_ill")["value"]), float(ins.pop("utility_norm")["value"])
    c = ins.pop("cost_per_year_ill")
    r = _rate()
    q_pv = cost_pv = 0.0
    for sex in ("Male", "Female"):          # a child of either sex, averaged
        surv = 1.0
        for t in range(0, 110):
            disc = (1 + r) ** -(t + 0.5)
            if onset <= t < onset + dur:
                q_pv += surv * disc * (u_norm - u_ill) / 2
                cost_pv += surv * disc * float(c["value"]) / 2
            elif t >= onset + dur:
                q_pv += surv * disc * u_norm / 2          # years the condition takes
            surv *= 1.0 - qx_for_age(t, sex)
    ins["qaly"] = {"value": round(q_pv, 5), "source": f"{d['qaly_source']}; from onset at {onset:g} for {dur:g} years, discounted from birth (SSA period life table 2023, 3%)"}
    ins["cost"] = {"value": round(cost_pv, 2), "price_year": c["price_year"], "source": f"{c['source']}; yearly from onset, discounted from birth"}
    up = ins.pop("uptake")
    proc = ins.pop("procedure_cost")
    if "p_event" not in ins:
        pt, pen = ins.pop("p_transmission"), ins.pop("penetrance")
        ins["p_event"] = {"value": round(float(pt["value"]) * float(pen["value"]), 6), "source": f"{pt['source']}; {pen['source']}"}
    ins["rrr"] = {"value": float(up["value"]), "source": up["source"]}
    ins["intervention"] = {"value": round(float(up["value"]) * float(proc["value"]), 2), "price_year": proc["price_year"],
                           "source": f"{proc['source']}, paid by the {float(up['value']):.0%} who use it"}


def _unsummed(e: dict, dec: dict) -> dict:
    """A figure computed at an assumed age is shown and never summed (the engine fails closed on age): an assumption-based figure becomes the value
    if the age is as assumed, and a conditional one keeps its value if the context arises but loses its expectation."""
    if not dec.get("age_assumed"):
        return e
    if e["state"] == pv.ASSUMPTION_BASED and e.get("projected_value") is not None:
        return {**e, "state": pv.CONDITIONAL, "conditional_value": e["projected_value"], "projected_value": None,
                "context": "your age is observed (the figure is at an assumed age)",
                "sound_text": "Conditional: a value is computed only at an observed age; this one is at an assumed age"}
    if e["state"] == pv.CONDITIONAL:
        return {**e, "projected_value": None}
    return e


# ── clonal hematopoiesis ─────────────────────────────────────────────────────────────────────────────────────────────────────────
def _chip_entries(chip: dict, modeled_total: dict, person: dict) -> list:
    fs = chip.get("findings") or []
    if not chip.get("available") or not fs:
        return []
    from econ.totals.modeled_total import CAD_IN_BAND, cad_statin_gate, restated_dcost
    names = ", ".join(f"{f['gene']} {f['change']}" for f in fs)
    finding = f"Clonal hematopoiesis ({names})"
    gene = "/".join(dict.fromkeys(f["gene"] for f in fs))
    why = "No guideline recommends an action for clonal hematopoiesis, so no published anchor prices it (decision D-040)"
    cfg = _data()["chip"]
    out = []
    # the coronary half: the CAD polygenic score's statin decision, the clone standing in for a top-fifth score
    base = _base(finding + ": coronary risk", gene, why, "chip")
    decisions = list((modeled_total or {}).get("decisions") or ())
    if any(d.get("decision") == "prs_cad_statin" for d in decisions):
        out.append({**base, "state": pv.COUNTED_ELSEWHERE, "pointer": "the statin decision is already valued by the CAD polygenic score's row; the clone would "
                                                                     "value the same decision twice"})
    else:
        labs = (person or {}).get("labs") or {}
        g = cad_statin_gate(labs=labs, age=(person or {}).get("age"), sex=(person or {}).get("sex"), current=(person or {}).get("current_drugs") or ())
        saved = -restated_dcost(CAD_IN_BAND)                                     # the source's 2019 dollars, restated once (E-102)
        val = round(CAD_IN_BAND.dqaly * _wtp() + saved, 2)                       # the CAD decision's own value, as modeled_total computes it
        ins = {"QALYs gained per reclassified adult (CAD statin decision)": round(CAD_IN_BAND.dqaly, 5),
               "cost saved per reclassified adult (USD, the source's 2019 dollars restated to the price year)": round(saved, 2),
               "coronary hazard ratio with a clone (Jaiswal 2017)": cfg["chd_hr"]["value"]}
        src = "; ".join([*CAD_IN_BAND.sources, cfg["chd_hr"]["source"]])
        asm = list(cfg["assumptions"])
        if g["state"] == "in_band":
            out.append({**base, "state": pv.ASSUMPTION_BASED, "projected_value": val, "projected_terms": {"inputs": ins, "net": val},
                        "assumptions": asm, "source": src, "decision": "chip_cad_statin"})
        elif g["state"] == "decided":
            out.append({**base, "state": pv.COMPUTED_ZERO, "sound_value": 0.0, "pointer": g["why"],
                        "sound_text": f"Computed: zero, because conventional risk already decides the statin ({g['why']})"})
        else:
            out.append({**base, "state": pv.CONDITIONAL, "sound_text": "Conditional: a value exists only if the 10-year coronary risk is five to under twenty percent",
                        "conditional_value": val, "context": "10-year ASCVD risk of five to under twenty percent, age 40-75, not taking a statin",
                        "projected_value": None, "projected_terms": {"inputs": ins}, "source": src,
                        "assumptions": [*asm, "no sourced chance that the context arises, so no expected value"],
                        "pointer": f"the CAD statin decision's value, {val:,.2f} USD, if the risk falls in that band ({g['why']})"})
    # the blood-cancer half: no action changes it
    hb = _base(finding + ": blood cancer", gene, why, "chip")
    out.append({**hb, "state": pv.COMPUTED_ZERO, "sound_value": 0.0, "source": cfg["heme_zero"]["source"],
                "sound_text": "Computed: zero from the published evidence (no action is known to change the risk)", "pointer": cfg["heme_zero"]["why"]})
    return out


# ── mitochondrial DNA ────────────────────────────────────────────────────────────────────────────────────────────────────────────
def _conditional(base: dict, dec: dict, p: float | None, ctx: str, extra_src: str = "") -> dict:
    """The value if a clinical context arises, and its expectation when a sourced chance of the context exists (projected_value.CONDITIONAL)."""
    t = nmb_terms(dec)
    ins = {"value if the context arises (USD)": t["net"], **t["inputs"], **({"ten-year chance of the context": p} if p is not None else {})}
    return {**base, "state": pv.CONDITIONAL, "sound_text": f"Conditional: a value exists only if {ctx}", "conditional_value": t["net"], "context": ctx,
            "projected_value": (None if p is None else round(t["net"] * p, 2)), "projected_terms": {"inputs": ins, "net": t["net"]},
            "assumptions": list(dec.get("assumptions") or ()) + ([] if p is not None else ["no sourced chance that the context arises, so no expected value"]),
            "source": "; ".join(t["sources"] + ([extra_src] if extra_src else [])),
            "pointer": f"'{dec['label']}': {t['net']:,.2f} USD if {ctx}", "decision": dec["key"]} | ({"projected_value": None} if dec.get("age_assumed") else {})


def callset_mtrnr1_entries(pgx: Mapping[str, Any] | None, existing: list, person: dict | None = None) -> list:
    """E-840: the aminoglycoside decision's conditional value for an MT-RNR1 increased-risk call made from the VCF (`pgx.mt_rnr1`), when the BAM scan did not already
    produce that entry. The same decision, inputs and labels as `_mito_entries`; only the source of the genotype differs (the callset), and the entry says so."""
    call = ((pgx or {}).get("drug_phenotypes") or {}).get("MT-RNR1") or {}
    if call.get("phenotype_code") != "PM" or any(e.get("decision") == "mtrnr1_aminoglycoside" for e in existing or ()):
        return []
    dec = _decision("mtrnr1_aminoglycoside", person or {})
    base = _base(f"MT-RNR1 {call.get('diplotype')}: aminoglycoside hearing loss (from the callset)", "MT-RNR1", dec["why"], "mito")
    pc = _in(dec, "p_context")
    return [_conditional(base, dec, float(pc["value"]), str(dec["context"]), _cite(pc))]


def person_for_values(args: Any, qc_result: Mapping[str, Any] | None, bloodwork_result: Any) -> dict:
    """The person fields the decision reads (sex from the QC, age as the run resolves it), for a stage that has the run's inputs and not the value-of-information person."""
    from wellness.life_stage_playbook import resolve_age
    return {"sex": (qc_result or {}).get("inferred_sex"), "age": resolve_age(getattr(args, "age", None), bloodwork_result)}


def with_callset_mtrnr1(values: dict | None, pgx: Mapping[str, Any] | None, person: dict | None, log: Any = print) -> dict | None:
    """`values` plus the callset's MT-RNR1 entry (E-840), or `values` unchanged (None stays None); a failure is logged and leaves the findings as they were."""
    try:
        extra = callset_mtrnr1_entries(pgx, (values or {}).get("entries") or [], person)
        return {**(values or {}), "entries": [*((values or {}).get("entries") or []), *extra], "label": (values or {}).get("label") or pv.PROJECTED_LABEL} if extra else values
    except Exception as exc:
        log(f"  WARNING: MT-RNR1 callset value failed ({type(exc).__name__}: {exc})")
        return values


def with_roh_family_planning(values: dict | None, assessment: dict | None, log: Any = print) -> dict | None:
    """`values` plus the ROH-adjusted family-planning entry (`econ/pathways/reproductive/roh_relatedness_value.py`), or `values` unchanged when the run identifies no condition or risk that bears on
    family planning, or ROH was not assessed (then there is no figure to carry). The entry is summed into the calculated total only (owner, 2026-12-13)."""
    try:
        from econ.pathways.reproductive.roh_relatedness_value import projected_entry
        e = projected_entry(assessment)
        if e is None:
            return values
        return {**(values or {}), "entries": [*((values or {}).get("entries") or []), e], "label": (values or {}).get("label") or pv.PROJECTED_LABEL}
    except Exception as exc:
        log(f"  WARNING: the ROH family-planning value failed ({type(exc).__name__}: {exc})")
        return values


def with_civic_drug_actions(values: dict | None, assessments: list | None, log: Any = print) -> dict | None:
    """`values` plus an entry for each level A or B CIViC drug-response item that has a value (`econ/research/drug_action_econ.py`), or `values` unchanged (None stays None) when none has one.
    A priced entry is summed into the calculated total only; one with no cited chance is shown and summed into nothing."""
    try:
        from econ.research.drug_action_econ import civic_entry
        extra = [e for e in (civic_entry(a) for a in assessments or ()) if e is not None]
        if not extra:
            return values
        return {**(values or {}), "entries": [*((values or {}).get("entries") or []), *extra], "label": (values or {}).get("label") or pv.PROJECTED_LABEL}
    except Exception as exc:
        log(f"  WARNING: the CIViC drug-response values failed ({type(exc).__name__}: {exc})")
        return values


def _mito_entries(mito: dict, person: dict) -> list:
    if not mito.get("available"):
        return []
    out = []
    a = mito.get("aminoglycoside") or {}
    if a.get("carrier"):
        dec = _decision("mtrnr1_aminoglycoside", person)
        vs = ", ".join(str(v["variant"]) for v in a.get("variants") or ())
        base = _base(f"MT-RNR1 {vs}: aminoglycoside hearing loss", "MT-RNR1", dec["why"], "mito")
        pc = _in(dec, "p_context")
        out.append(_conditional(base, dec, float(pc["value"]), str(dec["context"]), _cite(pc)))
    table = _data()["mito_variants"]
    for f in mito.get("findings") or ():
        cfg = table.get(str(f.get("variant"))) or table["_default"]
        base = _base(f"{f['variant']} ({f['gene']}): {f.get('disease') or 'mitochondrial disease'}", str(f.get("gene") or ""), cfg["why"], "mito")
        if cfg.get("state") in (pv.NO_MODEL_YET, pv.COUNTED_ELSEWHERE):      # not researched yet, or the MT-RNR1 row values it
            out.append({**base, "state": cfg["state"], "pointer": cfg["pointer"]})
        elif cfg.get("decision"):
            dec = _decision(cfg["decision"], person)
            smoker = ((person or {}).get("labs") or {}).get("smoker")
            if smoker is False:
                out.append({**base, "state": pv.COMPUTED_ZERO, "sound_value": 0.0, "source": _cite(_in(dec, "rrr")),
                            "sound_text": "Computed: zero, because the one action with a measured effect is not smoking, and you do not smoke",
                            "pointer": dec["label"]})
            elif smoker is True:
                out.append(_valued(base, dec, pv.ASSUMPTION_BASED))
            else:
                out.append(_conditional(base, dec, None, str(dec["context"])))
        else:
            out.append({**base, "state": pv.COMPUTED_ZERO, "sound_value": 0.0, "source": cfg["source"],
                        "sound_text": "Computed: zero from the published evidence (no action with a measured effect)", "pointer": cfg["zero_why"]})
    return out


# ── repeat expansions ────────────────────────────────────────────────────────────────────────────────────────────────────────────
#: the categories that make a repeat row a finding (risk.repeat_interpret.ATTENTION, by value)
FINDING_CATEGORIES = ("pathogenic", "full_mutation", "premutation", "reduced_penetrance", "intermediate", "no_consensus")
_LOW = "projected only if the genotype call is right; this input cannot establish it"


def _voi_zero(base: dict, dec: dict) -> dict:
    """A finding whose only action is not worth taking at its price (project, 2026-11-08, Friedreich ataxia: "Count it as zero"): by the
    value-of-information convention the cost-effective choice is not to act, so the finding is a computed zero; what acting would be worth
    is shown beside it, never summed."""
    q, c = _in(dec, "dqaly"), _in(dec, "dcost")
    net = round(float(q["value"]) * _wtp() - _restated(c), 2)
    to_person = round(float(q["value"]) * _wtp(), 2)
    return {**base, "state": pv.COMPUTED_ZERO, "sound_value": 0.0, "sound_text": "Computed: zero, because " + dec["zero_reason"],
            "projected_terms": {"inputs": {"QALYs gained by treating (lifetime, 3%)": float(q["value"]),
                                           "incremental cost of treating (USD, price year)": _restated(c),
                                           "value to the person, QALYs at the threshold (USD)": to_person,
                                           "net monetary benefit of treating at today's price (USD)": net}},
            "assumptions": list(dec.get("assumptions") or ()), "source": "; ".join(dict.fromkeys(_cite(x) for x in (q, c))),
            "pointer": f"treating at today's price: {net:,.2f} USD ({dec['figure_label']}); shown, never summed", "decision": dec["key"]}


def _role(r: dict, cfg: dict, sex: str | None) -> str:
    """Whose value the finding is: "affected" (the person's own condition), "carrier", "premutation_female" or "premutation_male", "reduced_penetrance"
    or "intermediate"."""
    cat = str(r.get("category") or "")
    female = str(sex or "").lower().startswith("f")
    if cat in ("intermediate", "no_consensus"):
        return "intermediate"
    if cat == "reduced_penetrance":
        return "reduced_penetrance"
    if r.get("inheritance") == "AR":            # risk.repeat_interpret decides it from both alleles and says so in the row's text
        return "affected" if "Both alleles expanded" in str(r.get("text")) else "carrier"
    if cat == "premutation":
        return "premutation_female" if female else "premutation_male"
    if r.get("inheritance") == "XL" and female and cfg.get("female_is_carrier"):
        return "carrier"                        # an X-linked expansion a woman carries for her sons (SBMA)
    return "affected"


def _fmr1_full_mutation(dec: dict, size: int) -> dict:
    """The chance a child inherits a full mutation from this mother's premutation, by her longer allele (Yrigollen 2014's model, one AGG, mother 30)."""
    t = _in(dec, "p_full_mutation_by_size")
    rows = sorted((int(k), float(v)) for k, v in t["value"].items())
    hit = [v for k, v in rows if k <= size]
    p_fm = hit[-1] if hit else 0.0
    f = _in(dec, "p_affected_given_full_mutation_and_inherited")
    return {"value": round(float(f["value"]) * p_fm, 6),
            "source": f"{t['source']} ({p_fm:g} at {size} repeats); times {float(f['value']):g} ({f['source']})"}


def _repeat_entries(repeats: dict, sex: str | None, person: dict) -> list:
    if not repeats.get("available"):
        return []
    loci, out = _data()["repeat_loci"], []
    for r in repeats.get("rows") or ():
        cat = str(r.get("category") or "")
        if r["flag"] not in ("attention", "low_confidence") or cat not in FINDING_CATEGORIES:
            continue                            # a thin call of a normal-range size is a prompt to confirm, not a finding to value
        gene, low = r["gene"], r["flag"] == "low_confidence"
        cfg = loci.get(gene) or {}
        cond = "; ".join(r.get("diseases") or ()) or "repeat expansion"
        label = f"{gene} repeat ({cat.replace('_', ' ')}): {cond}"
        role = _role(r, cfg, sex)
        actions = list(cfg.get(role) or ())
        made = []
        for act in actions:
            if act == "zero":
                zero = _data()["untreatable"][gene]
                made.append({**_base(label + ": to you", gene, zero["why"], "repeats"), "state": pv.COMPUTED_ZERO, "sound_value": 0.0,
                             "source": zero["source"], "sound_text": "Computed: zero from the published evidence (no treatment changes the course)",
                             "pointer": zero["why"]})
            elif act.startswith("pointer:"):
                made.append({**_base(label, gene, "no published model prices this finding", "repeats"), "state": pv.NO_MODEL_YET,
                             "pointer": act[len("pointer:"):].strip()})
            elif act.startswith("voi_zero:"):
                dec = _decision(act[len("voi_zero:"):], person)
                made.append(_voi_zero(_base(label + ": to you", gene, dec["why"], "repeats"), dec))
            else:
                dec = _decision(act, person) if not act.startswith("repro_fxs") else None
                if act.startswith("repro_fxs"):
                    raw = _data()["decisions"][act]
                    size = max(r.get("alleles") or [0])
                    dec = _decision(act, person | {"_fmr1_p": _fmr1_full_mutation({**raw, "key": act}, int(size))})
                if dec.get("kind") == "reproductive":
                    e = _valued(_base(label + ": a prospective child", gene, dec["why"], "repeats"), dec, pv.REPRODUCTIVE,
                                ["a prospective child's value, kept out of the personal total"] + ([_LOW] if low else []))
                    made.append(e | {"pointer": "a prospective child's value, per planned pregnancy: shown, never in the personal total"})
                else:
                    made.append(_valued(_base(label + ": to you", gene, dec["why"], "repeats"), dec,
                                        pv.CALL_NOT_ESTABLISHED if low else pv.ASSUMPTION_BASED, [_LOW] if low else ()))
        if not made:                            # every finding is shown with a reason, never dropped for want of a model
            made.append({**_base(label, gene, "no published model prices this finding", "repeats"), "state": pv.NO_MODEL_YET,
                         "pointer": "no GenomeLens model of this finding yet; research pending, no number invented"})
        out += made
    return out


#: the registry's own gene names for the screens' keys, so a hard-gene reading finds the pediatric row that computes a value for it
_REGISTRY_GENES = {"GBA": "GBA1", "HBA": "HBA1 HBA2"}


def _registry_values(g: dict) -> list[dict]:
    """The pediatric registry's computed value for a hard-gene reading's gene (ped081 Gaucher for GBA, ped030 alpha-thalassemia for HBA), labeled Estimated,
    with the copy number the reader found put in front of it (RC9 M-03 / M-04): the reading is what the figure is about, and the registry's model is for
    a child with the condition, so the line says which it is and that the screen's number is not yet entered in the model. Nothing is priced."""
    from econ.totals.row_estimates import pediatric_unwired_estimates
    key = str(g.get("key") or g.get("gene") or "").upper()
    out = []
    for e in pediatric_unwired_estimates(_REGISTRY_GENES.get(key, "")):
        context = str(g.get("reading") or "").strip()
        n = g.get("total_cn")
        # THE ROW IS FOR A CHILD WITH THE CONDITION; THE READING IS THIS GENOME'S (agrees with the reproductive alpha-globin record,
        # `econ.pathways.reproductive.alpha_globin`: three copies are a silent carrier and two are trait or a pair of single-gene deletions, and a child's
        # Hb H disease depends on the partner). Said here so the two surfaces never read as contradicting each other.
        if key == "HBA" and isinstance(n, int):
            if n in (2, 3):
                context += ("; a carrier-level reading, so the chance of a child with this condition depends on the partner, which the reproductive table's "
                            "alpha-globin record gives")
            elif n < 2:
                context += "; fewer copies than a carrier has, a reading about this genome's own health and not the child's"
        weights = "; ".join(str(x) for x in g.get("estimates") or () if x)
        out.append({"label": e["label"], "value_usd": e["value_usd"], "qaly": e["qaly"], "payer_cost": e["payer_cost"], "estimate": e["kind"],
                    "text": (f"This genome reads {context}. " if context else "") + e["text"] + "; the screen's reading is not yet entered in it",
                    "basis": e["basis"] + (f". Weights for a copy number the reader could not call: {weights}" if weights else ""), "flag": e["flag"]})
    return out


def _hard_gene_entries(h: dict) -> list[dict]:
    """One entry per hard-gene finding (risk/hard_gene_readings.py, P1.3, 2026-11-30). No GenomeLens model prices a screen from short reads at these genes, so each is shown with that reason, a pointer
    to what the program prices for a variant-file call where it prices one (`MODEL_POINTERS`), and no invented number; the confirmation's laboratory fee is shown beside the reading. Where the pediatric
    registry computes a value for the gene, that value is shown beside the finding, labeled Estimated and never summed (`_registry_values`)."""
    out = []
    for g in (h or {}).get("genes") or ():
        shown = _registry_values(g)
        for f in g.get("findings") or ():
            out.append({**_base(f"{g['gene']}: {f}", g["gene"], "no GenomeLens model prices this screen finding from the reads", "hard_genes"), "state": pv.NO_MODEL_YET,
                        "pointer": g.get("model_pointer") or "no GenomeLens model of this finding yet; research pending, no number invented",
                        **({"shown_values": shown} if shown else {})})
    return out


# ── whole-gene deletions counted from read depth (E-880) ────────────────────────────────────────────────────────────────────────
#: Lerman 2015 (PMID 25588294, Table of quit rates by arm and nicotine-metabolite-ratio group), 12-month biochemically confirmed abstinence among SLOW metabolizers: nicotine patch 19.4%, varenicline 14.1%
#: (normal metabolizers: patch 13.1%, varenicline 16.0%). Life-years gained by quitting at 25 to 34, 35 to 44 and 45 to 54 years of age: about 10, 9 and 6 (Jha 2013, PMID 23343063).
_CESSATION_12M_SLOW = {"patch": 0.194, "varenicline": 0.141}
_QUIT_LIFE_YEARS = ((25, 35, 10.0), (35, 45, 9.0), (45, 55, 6.0))
_CESSATION_CITE = "Lerman 2015, Lancet Respir Med, PMID 25588294 (quit rates); Jha 2013, N Engl J Med, PMID 23343063 (life-years gained by quitting)"


def _cyp2a6_cessation(card: dict, person: dict, modeled_total: dict) -> dict:
    """The conditional estimate for a person with a CYP2A6 deletion who smokes: choosing the patch over varenicline (the trial's better arm for a slow metabolizer) changes the chance of
    a 12-month quit by 5.3 points, times the life-years a quit gains at this age, discounted, at the willingness to pay. Labeled Estimated, shown beside the row, in no total."""
    smoker = ((person or {}).get("labs") or {}).get("smoker")
    base = _base("CYP2A6 *4 deletion: choosing a quit-smoking medicine", "CYP2A6", "A deleted CYP2A6 copy slows nicotine clearance; the choice between varenicline and the patch is the one decision that follows.", "structural")
    if smoker is not True:
        why = "smoking status is not recorded for this run" if smoker is None else "you are recorded as not smoking"
        return {**base, "state": pv.NO_MODEL_YET, "sound_text": "Not applicable: the estimate applies only if you smoke and are choosing a quit-smoking medicine",
                "pointer": f"Not applicable: {why}. If you smoke, the card above gives the published trial result."}
    age = (person or {}).get("age")
    assumed = age is None
    a = 40.0 if assumed else float(age)
    ly = next((v for lo, hi, v in _QUIT_LIFE_YEARS if lo <= a < hi), None)
    if ly is None:
        return {**base, "state": pv.NO_MODEL_YET, "sound_text": "Not estimated: no published life-years figure covers this age",
                "pointer": "The published life-years gained by quitting are given for ages 25 to 54; none is used outside them."}
    from econ.totals.row_estimates import _remaining_life_discount
    rd = _remaining_life_discount(a, _rate())
    factor = (rd[1] / rd[0]) if rd else 1.0
    dp = _CESSATION_12M_SLOW["patch"] - _CESSATION_12M_SLOW["varenicline"]
    qaly = dp * ly * factor
    usd = round(qaly * _wtp(), 2)
    pts = round(dp * 100, 1)
    copies = card.get("deleted_copies")
    text = (f"If you smoke: choosing the nicotine patch over varenicline, as the trial favored for slow nicotine metabolizers, changes the chance of a 12-month quit by about {pts:g} points, "
            f"about {qaly:.2f} discounted life-years, about ${usd:,.0f} at the willingness to pay")
    basis = (f"Quit rates at 12 months in slow metabolizers: patch {_CESSATION_12M_SLOW['patch']:.1%}, varenicline {_CESSATION_12M_SLOW['varenicline']:.1%} (Lerman 2015, PMID 25588294). Life-years "
             f"gained by quitting at about this age: {ly:g} (Jha 2013, PMID 23343063), discounted at the program's rate over remaining life (factor {factor:.2f}) and valued at the program's "
             f"willingness to pay per QALY. FLAG: the trial's treatment difference in slow metabolizers was not statistically significant (end of treatment odds ratio 1.13, 95% CI 0.74 to 1.71); "
             f"the slow group was defined by the measured nicotine metabolite ratio, which this copy count ({copies} deleted of 2) does not give; a 12-month quit is treated as a permanent quit "
             f"and life-years are not quality-adjusted; medicine costs are not netted; " + (f"age not recorded, {a:g} assumed. " if assumed else "") + "Not in any total")
    ent = {**base, "state": pv.NO_MODEL_YET, "sound_text": "Conditional estimate, not a projected value", "source": _CESSATION_CITE,
           "assumptions": ["the deletion is read as a slow metabolizer, which the measured nicotine metabolite ratio would confirm"] + (["age not observed: 40 assumed"] if assumed else []),
           "shown_values": [{"label": pl.ESTIMATED, "text": text, "basis": basis, "value_usd": usd, "estimate": "cyp2a6_cessation_choice", "flag": "not significant in the trial; deletion is not the measured class"}],
           "pointer": "Conditional on smoking; shown beside the card and in no total."}
    return ent


def _structural_entries(structural: dict, person: dict, modeled_total: dict) -> list:
    out = []
    for c in (structural or {}).get("cards") or ():
        if c.get("gene") == "CYP2A6" and c.get("status") == "called" and (c.get("deleted_copies") or 0) >= 1:
            out.append(_cyp2a6_cessation(c, person, modeled_total))
    return out


def _with_row_estimates(entries: list[dict], modeled_total: dict, person: dict) -> list[dict]:
    """RC7 D-A-112: a read-scan row with no model of its own gets the labeled estimate the report already holds for exactly that reading (`row_estimates`), beside its verdict and never in a total.

    The estimates were built only from the modeled-total rows, so a reading that came from the reads (an alpha-globin copy number of three) never reached its rule and printed "no model prices this" while
    `row_estimates` held `hba2_triplication`. The entry's own text is run through the same rules, as `projected_value.entries_for` does for a finding row."""
    from econ.totals import row_estimates as RE
    try:
        wtp = float(modeled_total.get("wtp") or 0) or None
    except (TypeError, ValueError):
        wtp = None
    out = []
    for e in entries:
        if e.get("state") == pv.NO_MODEL_YET and not e.get("shown_values"):
            have = list(modeled_total.get("row_estimates") or ()) + RE.build(pgx_unresolved=[], rows=[e], wtp=wtp or 0.0, sex=person.get("sex"))
            shown = RE.shown_for(e, have, wtp)
            if shown:
                e = {**e, "shown_values": shown}
        out.append(e)
    return out


def _karyotype_entries(k: dict | None) -> list[dict]:
    """The sex-chromosome constitution finding (RC9): the depth's call, the published burden and the priced confirmatory karyotype, labeled and in no total. No model prices it, so the entry is NO_MODEL_YET and carries the figures as a labeled shown value."""
    if not k:
        return []
    conf = k.get("confirmation") or {}
    basis = (f"core.sex_karyotype from the X and Y depth ({k.get('confidence')} confidence); the confirming karyotype's price is the CMS Clinical Laboratory Fee Schedule CY2026 rate (CPT {conf.get('cpt')})"
             if conf else "core.sex_karyotype from the X and Y depth")
    e = {**_base(f"Sex chromosomes read as {k['karyotype']} from the depth", "X/Y", "no published model prices what an unrecognized sex-chromosome constitution changes", "karyotype"), "state": pv.NO_MODEL_YET,
         "pointer": "a blood karyotype confirms or rules this out",
         "shown_values": [{"label": k.get("label") or "Estimated", "text": k["text"], "basis": basis, "value_usd": None, "cost_usd": conf.get("rate_usd"), "estimate": "karyotype",
                           "flag": "an estimate from depth; confirm with a karyotype; in no total"}]}
    return [e]


def value_read_findings(read_findings: dict | None, modeled_total: dict | None = None, person: dict | None = None) -> dict:
    """{"entries": [...]} for every finding of risk.read_findings.build, in the projected-value vocabulary; empty when no read-level scan ran."""
    if not read_findings or not read_findings.get("available"):
        return {"entries": []}
    rep = read_findings.get("repeats") or {}
    entries = (_repeat_entries(rep, rep.get("sex"), person or {}) + _mito_entries(read_findings.get("mito") or {}, person or {})
               + _chip_entries(read_findings.get("chip") or {}, modeled_total or {}, person or {}) + _hard_gene_entries(read_findings.get("hard_genes") or {})
               + _structural_entries(read_findings.get("structural") or {}, person or {}, modeled_total or {}) + _karyotype_entries(read_findings.get("karyotype")))
    return {"entries": _with_row_estimates(entries, modeled_total or {}, person or {}), "label": pv.PROJECTED_LABEL}
