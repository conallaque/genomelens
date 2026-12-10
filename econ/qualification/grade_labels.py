# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""MODEL GRADE LABELS: the one line under a research value that says what its model rests on (project, 2026-11-02).

GenomeLens makes these numbers, so each one carries a short label of what it rests on, in the words a reader can follow, under the value
itself. This module is the ONE place that builds it. Every surface (the category pages, the opportunity page, the economic analysis, the
findings-first sheets, the payload and the model-grade table) reads the same record, so a value cannot appear on one page without it.

WHERE THE GRADE COMES FROM. `econ/audit/research_grade.py` (a developer tool) grades the pediatric economist models by a stated rule:
drivers sourced, every cost with a price year, a probabilistic sensitivity analysis, and a check against a published model. Its result is
generated into `data/pediatric_registry/research_grade.json`; this module reads that file. The program never imports the tool, and a
freshness test fails if the file and the models disagree.

THE WORDS. The label says "not externally validated". That follows `econ/qualification/validation_record.py`, which keeps four things
apart: reproducing a source's printed outputs, cross-checking against a model by others, recomputing printed arithmetic, and EXTERNAL
VALIDATION against observed outcomes. No model here has had the last, and the record says so, so the label never says "validated".

THREE KINDS OF ROW.
  * A pediatric row whose model is graded (19 of the 58 priced rows): the grade's level, the unsourced inputs it rests on, and the
    inputs whose range changes the sign of the result, each in plain words.
  * A pediatric row that is an analyst scenario (the other 39): it has no one-way analysis or sensitivity analysis to grade, so the label
    says only what the registry itself records, the number of its inputs that are assumptions.
  * Any other research-tier row (Alport, Lynch, and so on): "research tier, not externally validated", or, where the validation record
    holds a reproduction or a cross-check, that.
Nothing is derived here beyond counting what those records hold.
"""
from __future__ import annotations

import json
import pathlib
from functools import lru_cache

ROOT = pathlib.Path(__file__).resolve().parents[2]
GRADES = ROOT / "data" / "pediatric_registry" / "research_grade.json"
SCHEMA = "model_grade_label/1"

NOT_VALIDATED = "not externally validated"
RESEARCH_GRADE = "RESEARCH_GRADE"
UNVALIDATED = "RESEARCH_GRADE_UNVALIDATED"
DEVELOPMENTAL = "DEVELOPMENTAL"
SCENARIO = "ANALYST_SCENARIO"
RESEARCH_TIER = "RESEARCH_TIER"

#: Rows outside the pediatric registry that the validation record has checked, by decision-key prefix. A test requires each prefix to
#: match a real row, so a renamed row cannot silently lose its statement.
RECORDED_CHECKS = (
    ("carrier_hh_male_degraaff", "Reproduces de Graaff 2017's printed outputs (validation record); " + NOT_VALIDATED + " against observed outcomes."),
    # the leading adult HFE row (A19): morbidity calibrated to one cohort, so it matches that cohort by construction
    ("carrier_hh_male", "de Graaff 2017's model with its untreated morbidity calibrated to the Melbourne cohort (validation record: "
                        "the source's own parameters miss it); a calibration, not a validation; " + NOT_VALIDATED + "."),
    ("carrier_hh_", "Reproduces de Graaff 2017's printed outputs (validation record); " + NOT_VALIDATED + " against observed outcomes."),
    # the comparison is not named: page one never names the secondary published-strategy comparison (validation_record.py)
    ("carrier_lynch", "Cross-checked against a model developed by others (validation record); " + NOT_VALIDATED + "."),
)
GENERIC_LINE = "Research-tier model, " + NOT_VALIDATED + "."


@lru_cache(maxsize=1)
def _grades_by_rank() -> dict:
    doc = json.loads(GRADES.read_text(encoding="utf-8"))
    return {int(g["rank"]): g for g in doc["models"].values()}


COMPARATORS = ROOT / "data" / "pediatric_registry" / "validation_comparators.json"


@lru_cache(maxsize=1)
def _comparators() -> dict:
    """What the search for a published model to reproduce found, per graded model (validation_comparators.json)."""
    return json.loads(COMPARATORS.read_text(encoding="utf-8"))["models"]


REVIEWS = ROOT / "data" / "pediatric_registry" / "formula_review.json"


def _review_text(rec: dict | None) -> str:
    """The sign-off line for a model's formulas: who read them, when, what they checked and found; or that none is recorded."""
    rec = rec or {}
    if not rec.get("reviewed_by"):
        return "Formula review: not yet recorded."
    checks = rec.get("checks_passed")
    done = ("checks passed" if checks is True else "a check failed" if checks is False else str(checks or "").strip())
    return (f"Formulas reviewed by {rec['reviewed_by']} on {rec.get('reviewed_on') or 'an unrecorded date'}"
            + (f"; {done}" if done else "") + (f"; {rec['notes']}" if rec.get("notes") else "") + ".")


@lru_cache(maxsize=1)
def _reviews() -> dict:
    return json.loads(REVIEWS.read_text(encoding="utf-8"))["models"]


@lru_cache(maxsize=1)
def _conditions() -> dict:
    from econ.parameters import pediatric_registry_values as prv
    return {c["id"]: c for c in prv.load()["conditions"]}


def _names(g: dict, keys: list[str]) -> list[str]:
    return [g.get("names", {}).get(k, k) for k in keys]


def _unsourced(g: dict) -> str:
    """'rests on ...' for the unsourced drivers: the input named when there is one, else a count and the first."""
    names = _names(g, g["unsourced_drivers"])
    if len(names) == 1:
        return f"rests on an unsourced input ({names[0]})"
    return f"rests on {len(names)} unsourced inputs, including {names[0]}"


def _crossing(g: dict) -> str:
    """The sign-change sentence: the input named when there is one, else a count and the first (the table lists them all)."""
    names = _names(g, g["sign_crossing"])
    which = names[0] if len(names) == 1 else f"{len(names)} inputs, including {names[0]}"
    return f" The result changes sign within the range of {which}."


def graded_line(g: dict) -> str:
    """The one line for a graded model: its level, why, and the inputs whose range changes the sign of the result."""
    level = g["level"]
    if level == RESEARCH_GRADE:
        line = "Research-grade model: its output reproduces a published model's (see the model-grade table); not validated against observed outcomes."
    elif level == UNVALIDATED:
        line = "Research-grade model, " + NOT_VALIDATED + "."
    else:
        why = []
        if g["unsourced_drivers"]:
            why.append(_unsourced(g))
        if g["missing_price_year"]:
            why.append("has costs with no stated price year")
        if not g["psa"]:
            why.append("has no probabilistic sensitivity analysis")
        line = "Developmental model, " + NOT_VALIDATED + (": it " + "; it ".join(why) if why else "") + "."
    if g["sign_crossing"]:
        line += _crossing(g)
    return line


def scenario_line(cond: dict) -> tuple[str, int, int]:
    """(the line, assumed inputs, all inputs) for an analyst-scenario row, counted from the registry's own parameter tiers."""
    params = cond["calculation"].get("parameters") or []
    n_assumed = sum(1 for p in params if p.get("tier") == "assumption")
    return (f"Analyst scenario, {NOT_VALIDATED}: {n_assumed} of its {len(params)} inputs are assumptions.", n_assumed, len(params))


#: The short form, for a narrow table cell: the level in words and the validation status, nothing the line says about particular inputs.
SHORT = {RESEARCH_GRADE: "Research-grade model, reproduces a published model", UNVALIDATED: "Research-grade model, " + NOT_VALIDATED,
         DEVELOPMENTAL: "Developmental model, " + NOT_VALIDATED, SCENARIO: "Analyst scenario, " + NOT_VALIDATED,
         RESEARCH_TIER: GENERIC_LINE.rstrip(".")}


def _record(line: str, basis: str, level: str, **more) -> dict:
    return {"schema": SCHEMA, "line": line, "short": SHORT[level] + ".", "basis": basis, "level": level, "status": NOT_VALIDATED, **more}


def label(key: str, research: bool = False) -> dict | None:
    """The label for a decision key, or None when the row needs none. A pediatric registry row always has one; any other row has one
    when it is research-tier (`research=True`)."""
    if key.startswith("carrier_ped_"):
        cond = _conditions().get(key.split("_")[2])
        if cond is None:
            return None
        g = _grades_by_rank().get(int(cond["original_rank"]))
        if g is not None:
            return _record(graded_line(g), "graded_model", g["level"], model=g["model"], condition=cond["condition"], registry_id=cond["id"])
        line, assumed, total = scenario_line(cond)
        return _record(line, "analyst_scenario", SCENARIO, model=None, condition=cond["condition"], registry_id=cond["id"],
                       assumed_inputs=assumed, inputs=total)
    if not research:
        return None
    for prefix, line in RECORDED_CHECKS:
        if key.startswith(prefix):
            return _record(line, "validation_record", RESEARCH_TIER)
    return _record(GENERIC_LINE, "research_tier", RESEARCH_TIER)


#: The lists of a modeled total whose rows are priced or held and so print a value.
LISTS = ("decisions", "alternatives", "conditional", "other_beneficiaries", "held_values")


def attach(row: dict, research_statuses: frozenset) -> dict:
    """Set `model_grade` on a modeled-total row that needs a label; return the row. `research_statuses` are the statuses the report
    calls research-tier, passed in so this module does not import the producer."""
    rec = label(str(row.get("decision") or row.get("key") or ""), research=row.get("status") in research_statuses)
    if rec is not None:
        row["model_grade"] = rec
    return row


def annotate(out: dict, research_statuses: frozenset) -> dict:
    """Label every priced and held row of a finished modeled total, in place. Called once, beside the ledger identities, after every row's
    status is final."""
    for name in LISTS:
        for row in out.get(name) or ():
            if isinstance(row, dict):
                attach(row, research_statuses)
    return out


def for_run(out: dict | None) -> list[dict]:
    """The model-grade table for ONE run: an entry for each labeled row of its modeled total (a pediatric registry row once, whatever its
    gene rows), each with all it states and the detail behind it. Other research-tier rows come after, one per decision. Empty when the
    run has no labeled row."""
    by_id = {r["registry_id"]: r for r in table()}
    seen, entries = set(), []
    for name in LISTS:
        for row in (out or {}).get(name) or ():
            rec = row.get("model_grade") if isinstance(row, dict) else None
            if not rec:
                continue
            rid = rec.get("registry_id")
            key = ("ped", rid) if rid else ("other", str(row.get("decision") or row.get("key") or ""))
            if key in seen:
                continue
            seen.add(key)
            entries.append(dict(by_id[rid]) if rid else {
                "registry_id": None, "condition": str(row.get("label") or row.get("decision") or ""), "state": "priced",
                "level": rec["level"], "model": None, "line": rec["line"], "decision": key[1]})
    return entries


def table() -> list[dict]:
    """The model-grade table: one entry per pediatric registry row that is priced or held, with everything its one-line label states and
    the detail behind it (every driver and its raw key, the price-year and sensitivity checks, the flag the line leaves out)."""
    rows = []
    for c in sorted(_conditions().values(), key=lambda c: int(c["original_rank"])):
        if c["calculation"].get("status") not in ("modeled", "modelled_not_wired"):
            continue
        g = _grades_by_rank().get(int(c["original_rank"]))
        wired = c["calculation"]["status"] == "modeled"
        if g is not None:
            rows.append({"registry_id": c["id"], "condition": c["condition"], "state": "priced" if wired else "held", "level": g["level"],
                         "model": g["model"], "line": graded_line(g),
                         "unsourced_drivers": [{"key": k, "name": g["names"].get(k, k)} for k in g["unsourced_drivers"]],
                         "sign_crossing": [{"key": k, "name": g["names"].get(k, k)} for k in g["sign_crossing"]],
                         "costs_without_price_year": list(g["missing_price_year"]), "psa": bool(g["psa"]),
                         "params_at_unrestated_2025_2026_prices": int(g["unrestated_2025_2026"]), "reasons": list(g["reasons"]),
                         "comparator": _comparators().get(g["model"]), "formulas": g["formulas"],
                         "review": _reviews().get(g["model"]), "review_text": _review_text(_reviews().get(g["model"]))})
        else:
            line, assumed, total = scenario_line(c)
            rows.append({"registry_id": c["id"], "condition": c["condition"], "state": "priced" if wired else "held", "level": SCENARIO,
                         "model": None, "line": line, "assumed_inputs": assumed, "inputs": total, "comparator": None,
                         "formulas": None, "review": None, "review_text": ""})
    return rows
