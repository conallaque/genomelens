# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The pharmacogenomic decision evidence table, and the rules a row must meet.

One row per decision -- drug x gene x actionable phenotype x indication --
in data/econ/pgx_decision_evidence.json. A value is per CARRIER of the
actionable genotype with the test cost removed (the genome is sequenced),
at $100,000/QALY from the US healthcare-sector perspective; exposure is a
NEW start, never annual prevalence. Research input only: no pricing code
reads this table yet.

The rules are code so that a row cannot claim a price its evidence does not
carry. In particular a priced row may not rest on an unverified lead, may
not use prevalence as a start probability, and must name its one assumption
when it has one; a zero must cite the guideline or trial that makes it zero.
"""
from __future__ import annotations

import json
import pathlib
import re
from functools import lru_cache

ROOT = pathlib.Path(__file__).resolve().parents[2]
TABLE = ROOT / "data" / "econ" / "pgx_decision_evidence.json"

PRICED_ALL = "PRICEABLE_ALL_SOURCED"
PRICED_ONE = "PRICEABLE_ONE_NAMED_ASSUMPTION"
ZERO = "ZERO_BY_EVIDENCE"
NOT_PRICEABLE = "NOT_PRICEABLE"
NEEDS_CALLER = "NEEDS_CALLER"
VERDICTS = (PRICED_ALL, PRICED_ONE, ZERO, NOT_PRICEABLE, NEEDS_CALLER)
PRICED = (PRICED_ALL, PRICED_ONE)

GRADES = ("HIGH", "MODERATE", "LOW-MODERATE", "LOW", "NONE")
MEASURES = ("initiation", "prevalence_only", "none_found", "not_applicable")
CHECKS = ("claude", "agent", "engine", "lead")
ASSUMPTION_KINDS = ("exposure", "parameter")
#: Sources that can make a value zero.
ZERO_ROLES = ("guideline", "effect")
REQUIRED = ("id", "drug", "gene", "phenotype", "indication", "engine_decision",
            "v1_state", "value_if_prescribed", "exposure", "grade", "verdict",
            "sources", "next_step")
_ID = re.compile(r"^(PMID:\d{7,8}|doi:10\.\S+)$")


@lru_cache(maxsize=1)
def load() -> dict:
    return json.loads(TABLE.read_text())


def rows() -> list[dict]:
    return list(load()["decisions"])


def engine_decisions(row: dict) -> tuple[str, ...]:
    """The engine decision keys a row describes (a row may cover several,
    e.g. one clinical decision modeled over two horizons)."""
    k = row.get("engine_decision")
    if k is None:
        return ()
    return (k,) if isinstance(k, str) else tuple(k)


def _sources_ok(rid: str, srcs, bad: list[str]) -> None:
    for s in srcs or ():
        if not _ID.match(str(s.get("id") or "")):
            bad.append(f"{rid}: source id {s.get('id')!r} is not a PMID or DOI")
        if s.get("check") not in CHECKS:
            bad.append(f"{rid}: source {s.get('id')} check {s.get('check')!r} "
                       f"not in {CHECKS}")


def validate(table: dict | None = None) -> list[str]:
    """Every rule breach in the table, as one sentence each."""
    t = load() if table is None else table
    bad: list[str] = []
    seen: set[str] = set()
    for r in t.get("decisions") or ():
        rid = str(r.get("id") or "?")
        missing = [k for k in REQUIRED if k not in r]
        if missing:
            bad.append(f"{rid}: missing {missing}")
            continue
        if rid in seen:
            bad.append(f"{rid}: duplicate id")
        seen.add(rid)
        ed = r["engine_decision"]
        if not (ed is None or isinstance(ed, str)
                or (isinstance(ed, list) and ed and all(isinstance(x, str) for x in ed))):
            bad.append(f"{rid}: engine_decision must be null, a key or a list of keys")
        verdict, val, exp = r["verdict"], r["value_if_prescribed"], r["exposure"]
        if verdict not in VERDICTS:
            bad.append(f"{rid}: verdict {verdict!r} not in {VERDICTS}")
        if r["grade"] not in GRADES:
            bad.append(f"{rid}: grade {r['grade']!r} not in {GRADES}")
        if exp.get("measure") not in MEASURES:
            bad.append(f"{rid}: exposure measure {exp.get('measure')!r} not in "
                       f"{MEASURES}")
        if not r["sources"]:
            bad.append(f"{rid}: no sources")
        _sources_ok(rid, r["sources"], bad)
        verified = [s for s in r["sources"] if s.get("check") != "lead"]
        usd = val.get("usd")

        if verdict in PRICED:
            if not verified:
                bad.append(f"{rid}: a priced row rests only on unverified leads")
            if exp.get("measure") == "prevalence_only":
                bad.append(f"{rid}: prevalence used as a start probability")
            if usd is not None and not isinstance(val.get("price_year"), int):
                bad.append(f"{rid}: a priced value carries no price year")
        if verdict == PRICED_ALL:
            if usd is None:
                bad.append(f"{rid}: fully sourced but no value")
            if r.get("named_assumption"):
                bad.append(f"{rid}: fully sourced yet names an assumption")
            if exp.get("measure") != "initiation":
                bad.append(f"{rid}: fully sourced without a sourced start probability")
        if verdict == PRICED_ONE:
            if not r.get("named_assumption"):
                bad.append(f"{rid}: one-assumption verdict names no assumption")
            kind = r.get("named_assumption_kind")
            if kind not in ASSUMPTION_KINDS:
                bad.append(f"{rid}: assumption kind {kind!r} not in {ASSUMPTION_KINDS}")
            if exp.get("measure") != "initiation" and kind != "exposure":
                bad.append(f"{rid}: no start probability, and the one assumption "
                           f"is not the start probability")
            if usd is None and not r.get("value_pending"):
                bad.append(f"{rid}: no value and no statement of what it awaits")
        if verdict == ZERO:
            if usd != 0:
                bad.append(f"{rid}: a zero verdict with value {usd!r}")
            if not any(s.get("role") in ZERO_ROLES for s in verified):
                bad.append(f"{rid}: a zero cites no verified guideline or trial")
        if verdict == NEEDS_CALLER and not r.get("caller_needed"):
            bad.append(f"{rid}: needs a caller but names none")
        if verdict == NOT_PRICEABLE and not r.get("reason"):
            bad.append(f"{rid}: not priceable but gives no reason")

    panel = t.get("panel") or {}
    if panel and panel.get("never_add_to_per_drug_rows") is not True:
        bad.append("panel: must be marked never_add_to_per_drug_rows")
    _sources_ok("panel", panel.get("sources"), bad)
    for c in t.get("v1_corrections") or ():
        if c.get("status") not in ("verified", "agent"):
            bad.append(f"correction {c.get('id')}: status {c.get('status')!r}")
        if not c.get("where"):
            bad.append(f"correction {c.get('id')}: no location")
    return bad
