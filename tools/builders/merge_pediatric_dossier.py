# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Merge one researched dossier into the pediatric registry.

A dossier (docs/research/pediatric/inputs/pedNNN.json) carries the sourced inputs the research-grade audit reads
(`input_research`), the model proposal, and the PubMed verification log. This writes `input_research` into the
condition's calculation slot. The model itself lives in econ/pediatric_models.py; regenerate its output with
tools.build_pediatric_models afterwards.

    python3 -m tools.merge_pediatric_dossier docs/research/pediatric/inputs/ped069.json
"""
from __future__ import annotations
# Restructure Phase 6: `tools.merge_pediatric_dossier` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.merge_pediatric_dossier"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "merge_pediatric_dossier", _sys.modules[__name__])

import json
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parents[2]
REG = ROOT / "data" / "pediatric_registry" / "registry.json"
INPUT_KEYS = ("birth_prevalence_genotype", "penetrance_by_age", "usual_care_detection_age", "test_sensitivity_specificity",
              "uptake", "change_in_action", "absolute_outcome_difference", "utilities", "program_costs", "downstream_costs",
              "mortality", "family_cascade")


def check(dossier: dict) -> list[str]:
    """Problems that would make the registry entry misleading; empty means mergeable."""
    problems = []
    ir = dossier.get("input_research") or {}
    inputs = ir.get("inputs") or {}
    for k in INPUT_KEYS:
        e = inputs.get(k)
        if not e:
            problems.append(f"input {k} missing")
            continue
        if not e.get("status"):
            for f in ("value", "source", "evidence_tier", "verification"):
                if e.get(f) in (None, ""):
                    problems.append(f"input {k}: sourced entry without {f}")
        elif e["status"] == "NOT_FOUND" and not e.get("queries"):
            problems.append(f"input {k}: NOT_FOUND without the queries that were run")
    return problems


SLOT_OF = {"birth_prevalence_genotype": "birth_prevalence_genotype", "penetrance_by_age": "penetrance_by_age",
           "usual_care_detection_age": "usual_care_detection_age", "test_sensitivity_specificity": "test_sensitivity_specificity",
           "uptake": "uptake", "change_in_action": "change_in_action", "absolute_outcome_difference": "absolute_outcome_difference",
           "utilities": "utilities", "program_costs": "program_costs", "downstream_costs": "downstream_costs",
           "mortality": "mortality", "family_cascade": "family_cascade"}


def _slot(entry: dict) -> dict:
    """The registry's per-input slot, in the shape the earlier researched conditions use: the first listed source,
    with a note that says how many were listed and carries its caveat."""
    blank = {"value": None, "low": None, "high": None, "distribution": None, "source": None, "evidence_tier": None, "note": None}
    status = str(entry.get("status") or "")
    if status == "NOT_FOUND":
        q = "; ".join(entry.get("queries", [])[:3])
        return {**blank, "note": f"NOT_FOUND: {q}. Would qualify: {entry.get('would_qualify', '')}"}
    listed = entry.get("entries") or []
    first = listed[0] if listed else entry
    n = len(listed) if listed else 1
    label = f"{status.split(' ')[0]}: " if status.startswith("PROXY") else ""
    note = f"{label}{n} source(s) listed in input_research; first shown. {first.get('caveat') or entry.get('note') or ''}".strip()
    return {**blank, "value": first.get("value"), "low": first.get("low"), "high": first.get("high"),
            "source": first.get("source"), "evidence_tier": first.get("evidence_tier"), "note": note}


def merge(dossier_path: pathlib.Path, rank: int | None = None) -> str:
    dossier = json.loads(pathlib.Path(dossier_path).read_text(encoding="utf-8"))
    problems = check(dossier)
    if problems:
        raise SystemExit("refusing to merge:\n  " + "\n  ".join(problems))
    doc = json.loads(REG.read_text(encoding="utf-8"))
    rank = rank or int(pathlib.Path(dossier_path).stem.replace("ped", ""))
    cond = next(c for c in doc["conditions"] if c["original_rank"] == rank)
    cond["calculation"]["input_research"] = dossier["input_research"]
    for k, e in dossier["input_research"]["inputs"].items():
        if k in cond["calculation"]["inputs"]:
            cond["calculation"]["inputs"][k] = _slot(e)
    REG.write_text(json.dumps(doc, indent=1, ensure_ascii=False), encoding="utf-8")
    return cond["condition"]


if __name__ == "__main__":
    for p in sys.argv[1:]:
        print("merged input_research for", merge(pathlib.Path(p)))
