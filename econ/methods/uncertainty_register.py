# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The uncertainty assessment (HEMA report 2, section 3.5): what is uncertain in the pooled reference case, why, how it is represented,
and whether it could be reduced.

The curated rows live in data/econ/uncertainty_register.json. Rows marked `auto` are completed here at run time from the parameter
registry, the provenance audit and the engine's impact inventory, so a count printed in the report is the count the engine used.
Scenario values are each parameter's own registered low or high; nothing here invents a value.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.uncertainty_register` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.uncertainty_register"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "uncertainty_register", _sys.modules[__name__])

import json
import pathlib
from collections import defaultdict

from econ.parameters import params as ep

ROOT = pathlib.Path(__file__).resolve().parents[2]
REGISTER_PATH = ROOT / "data" / "econ" / "uncertainty_register.json"

_RESOLVABILITY = ("research", "persists", "resolves_over_time", "correct_now")
_AUTO = ("sampleable_count", "unregistered_count", "assumption_count", "correlation_groups", "impact_inventory",
         "evidence_populations")
POPULATIONS_PATH = ROOT / "data" / "econ" / "parameter_populations.json"


def evidence_populations() -> dict:
    """The population or setting each registered parameter's citation states (data/econ/parameter_populations.json), counted."""
    doc = json.loads(POPULATIONS_PATH.read_text(encoding="utf-8"))
    rows = doc["parameters"]
    from collections import Counter
    kinds = Counter(r["kind"] for r in rows.values())
    stated = {k: r["stated"] for k, r in rows.items() if r["stated"]}
    us = sorted(k for k, s in stated.items() if any(w in s for w in ("US", "U.S.", "United States", "America")))
    other = {k: s for k, s in stated.items() if k not in us}
    return {"counts": dict(kinds), "n_registered": len(rows), "us_setting": us, "other_stated": other,
            "not_stated": sorted(k for k, r in rows.items() if r["kind"] == "not stated in the citation"),
            "curated": curated_populations()}


#: Population and setting terms looked for, verbatim, in the curated tables' attribution strings. Matching a term quotes the
#: attribution; nothing is inferred from an author, a journal or a country of publication.
_POP_TERMS = ("United States", "U.S.", "US", "Medicare", "Medicaid", "NHS", "UK", "United Kingdom", "England", "Canada", "Netherlands",
              "Dutch", "Danish", "Denmark", "Sweden", "Swedish", "Finland", "Finnish", "Iceland", "Japan", "Japanese", "Korea", "Korean",
              "Chinese", "Han Chinese", "Taiwan", "Thai", "Thailand", "Singapore", "India", "Indian", "African", "African American",
              "European", "Ashkenazi", "Hispanic", "Latino", "Asian", "Australia", "Australian", "France", "French", "German", "Germany",
              "Italy", "Italian", "Spain", "Spanish", "global")


def curated_populations() -> dict:
    """How many of the curated per-finding tables' numeric fields carry an attribution that names a population or setting."""
    import re
    try:
        from econ.totals import health_economics as _he
    except ImportError:
        return {"available": False}
    pat = re.compile(r"(?<![A-Za-z])(" + "|".join(re.escape(t) for t in sorted(_POP_TERMS, key=len, reverse=True)) + r")(?![A-Za-z])")
    skip = {"n", "count", "year", "version", "n_variants", "n_genes", "priority", "rank", "tier", "order"}
    total = named = 0
    entries = []
    for name, table in ep._curated_tables(_he):
        if not isinstance(table, dict):
            continue
        for key, e in ep.curated_entries(name, table):
            n = sum(1 for k, v in e.items() if isinstance(v, (int, float)) and not isinstance(v, bool) and k not in skip)
            if not n:
                continue
            src = e.get("src") or e.get("source") or e.get("evidence") or ""
            hits = sorted(set(pat.findall(src)))
            total += n
            if hits:
                named += n
                entries.append({"table": name, "entry": key, "named": hits})
    return {"available": True, "n_numeric_fields": total, "n_with_a_named_population": named, "entries": entries}


def load(path: pathlib.Path | str | None = None) -> dict:
    return json.loads(pathlib.Path(path or REGISTER_PATH).read_text(encoding="utf-8"))


def validate(doc: dict) -> list[str]:
    """Every way the register can mislead, as a list of problems (empty = valid)."""
    problems: list[str] = []
    cats, reps = doc.get("categories") or {}, doc.get("representations") or {}
    rows = doc.get("rows") or []
    ids = [r.get("id") for r in rows]
    if len(set(ids)) != len(ids):
        problems.append("row ids must be unique")
    by_id = {r.get("id"): r for r in rows}
    for r in rows:
        tag = r.get("id")
        for f in ("title", "why", "affects", "direction", "representation", "resolvability", "evidence_needed"):
            if not r.get(f):
                problems.append(f"{tag}: {f} is required")
        if r.get("category") not in cats:
            problems.append(f"{tag}: category {r.get('category')!r} is not one of {sorted(cats)}")
        if r.get("representation") not in reps:
            problems.append(f"{tag}: representation {r.get('representation')!r} is not one of {sorted(reps)}")
        if r.get("resolvability") not in _RESOLVABILITY:
            problems.append(f"{tag}: resolvability {r.get('resolvability')!r} is not one of {_RESOLVABILITY}")
        if r.get("auto") and r["auto"] not in _AUTO:
            problems.append(f"{tag}: auto {r['auto']!r} is not one of {_AUTO}")
        if r.get("representation") == "scenario" and not r.get("scenarios"):
            problems.append(f"{tag}: a scenario-represented row must name its scenarios")
        if r.get("category") == "method_problem" and r.get("resolvability") != "correct_now":
            problems.append(f"{tag}: a method problem is corrected, not carried as uncertainty (HEMA 3.3)")
    scen_ids = set()
    for s in doc.get("scenarios") or []:
        sid = s.get("id")
        scen_ids.add(sid)
        row = by_id.get(s.get("row"))
        if row is None:
            problems.append(f"{sid}: names row {s.get('row')!r}, which does not exist")
        elif sid not in (row.get("scenarios") or []):
            problems.append(f"{sid}: row {row['id']} does not list it (each scenario must answer an identified uncertainty, HEMA 4.5)")
        for o in s.get("overrides") or []:
            if o.get("param") not in ep.PARAMS:
                problems.append(f"{sid}: unknown parameter {o.get('param')!r}")
                continue
            p = ep.get(o["param"])
            if o.get("use") not in ("low", "high") or getattr(p, o["use"]) is None:
                problems.append(f"{sid}: {o['param']} has no registered {o.get('use')} value to use")
            if p.key in {q.key for q in ep.sampleable()}:
                problems.append(f"{sid}: {o['param']} is sampled in the PSA, so a scenario value would be overwritten by the draw")
    for r in rows:
        for sid in r.get("scenarios") or []:
            if sid not in scen_ids:
                problems.append(f"{r['id']}: lists scenario {sid!r}, which is not defined")
    return problems


def scenarios(doc: dict) -> list[dict]:
    """The scenarios with their override values read from the registry."""
    out = []
    for s in doc.get("scenarios") or []:
        ov = {o["param"]: float(getattr(ep.get(o["param"]), o["use"])) for o in s.get("overrides") or []}
        out.append({"id": s["id"], "row": s["row"], "title": s["title"], "overrides": ov})
    return out


def correlation_groups() -> list[dict]:
    """Sampled parameters that share a source citation: estimated from the same study, so the ones whose correlation could be
    estimated (HEMA 4.4). The engine draws each independently."""
    groups: dict[str, list[str]] = defaultdict(list)
    for p in ep.sampleable():
        c = (p.citation or "").strip()
        if c:
            groups[c].append(p.key)
    return [{"citation": c, "parameters": sorted(k)} for c, k in sorted(groups.items()) if len(k) >= 2]


def complete(doc: dict, *, provenance: dict | None = None, impact_inventory: list | None = None) -> list[dict]:
    """The register rows with the automatic fields filled in."""
    prov = provenance or {}
    rows = []
    for r in doc.get("rows") or []:
        r = dict(r)
        a = r.get("auto")
        if a == "sampleable_count":
            n = len(ep.sampleable())
            r["count"] = n
            r["title"] = f"Sampling uncertainty in {n} registered parameters"
        elif a == "unregistered_count":
            n = prov.get("n_unregistered")
            r["count"] = n
            if n is not None:
                r["title"] = f"{n} per-finding curated parameters held at their point estimates"
        elif a == "assumption_count":
            n = prov.get("n_assumption", len(ep.assumptions()))
            r["count"] = n
            r["title"] = f"{n} registered parameters are analyst judgments, not structured elicitation"
        elif a == "correlation_groups":
            g = correlation_groups()
            r["groups"] = g
            r["count"] = sum(len(x["parameters"]) for x in g)
            r["title"] = (f"{r['count']} sampled parameters from {len(g)} shared sources drawn independently" if g
                          else "No sampled parameters share a source citation")
        elif a == "evidence_populations":
            ev = evidence_populations()
            r["populations"] = ev
            r["count"] = ev["n_registered"]
        elif a == "impact_inventory":
            items = [i for i in (impact_inventory or []) if str(i.get("healthcare", "")).lower() != "included"]
            r["not_counted"] = [{"item": i.get("item"), "note": i.get("note"), "societal": i.get("societal")} for i in items]
            r["affects"] = "; ".join(str(i.get("item")) for i in items) + "; psychological effects of learning a result"
        rows.append(r)
    return rows


def outside_psa(rows: list[dict]) -> dict:
    """What the probabilistic analysis leaves out, named, not just "incomplete" (HEMA 4.6; 6.6 item 7)."""
    def pick(pred):
        return [{"id": r["id"], "title": r["title"], "category": r["category"], "representation": r["representation"],
                 "direction": r["direction"]} for r in rows if pred(r)]
    return {
        "scenario_only": pick(lambda r: r["representation"] == "scenario"),
        "not_represented": pick(lambda r: r["representation"] == "not_represented" and r["category"] != "method_problem"),
        "method_problems_to_correct": pick(lambda r: r["category"] == "method_problem" and r["representation"] != "corrected"),
        "corrected": pick(lambda r: r["representation"] == "corrected"),
        "across_thresholds": pick(lambda r: r["representation"] == "across_thresholds"),
    }
