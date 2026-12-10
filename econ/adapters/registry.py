# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The registry of research-model and model-audit adapters, and the runner that isolates each one.

Layer: L2 economics. `run_all(facts, budget=, log=)` runs every adapter in `ADAPTER_FILES` for one genome and returns the
`ResearchEconomicsResult` (`econ/contracts.py`); `run_partner(facts, log=)` builds the partner records (`PartnerArtifacts`), which
travel apart from it so they cannot reach the personal payload. Stage 21 (`pipeline/stages/research_economics.py`) calls both.

ISOLATION. Nothing here can stop a run. Each family file is imported on its own (statically, so the production-reachability scan
sees it); a file that fails to import becomes one "not computed" row naming it. Each adapter runs inside its own handler: an
exception, or a row that breaks a rule of `econ/adapters/rows.py`, becomes a "not computed: <reason>" row and a logged warning.
Only `Exception` is caught, so `EmissionDenied` and `KeyboardInterrupt` still propagate. A failure of the runner itself becomes one
"registry" row. Every not-applicable and not-computed row lists the adapter's modules.

WHAT NEVER HAPPENS. Research rows enter no total, no headline, no projected value, no additivity guard and no AI prompt: nothing
here writes to the run's results (the facts are copies), and the result has no headline field. The typed lifetime results behind
the rows pass through `econ.lifetime.outputs.headline_only`, which must return nothing; a row it would admit is not shown. A row
whose `decision_key` is a production row must not repeat that row's value (it carries only what production lacks).

Adding an adapter: see `econ/adapters/README.md`. No batch edits this file: every family file is already imported below.
"""
from __future__ import annotations

import time
from collections.abc import Callable, Mapping, Sequence
from typing import Any, cast

from econ.adapters.facts import RunFacts
from econ.adapters.rows import (
    DESCRIBES_MODEL,
    NO_VALUE_STATUSES,
    NOT_APPLICABLE,
    NOT_COMPUTED,
    NOT_YET_WIRED,
    USD_QUANTITIES,
    Adapter,
    Applicability,
    AuditEntry,
    Budget,
    PartnerArtifacts,
    ResearchRow,
    RowInvariantError,
    no_value_row,
    safe_reason,
)
from econ.contracts import ResearchEconomicsResult

__all__ = ["ADAPTER_FILES", "FRAMEWORK_MODULES", "SCHEMA", "Adapter", "Budget", "all_adapters", "counts", "import_failures",
           "run_all", "run_partner"]

SCHEMA = "research_econ/1"

#: The family files, in run order. Each exports `ADAPTERS: tuple[Adapter, ...]`; `partner` exports `build(facts)` instead.
ADAPTER_FILES = ("research_pediatric", "research_dpyd", "research_pgx", "research_iron_cvd", "research_alport",
                 "research_lifetime_timing", "audit_validation_ledger", "audit_models", "audit_coverage", "audit_pgx")
PARTNER_FILE = "partner"

#: The libraries the framework itself runs on every run, whatever applies: the headline guard below (`econ.lifetime.outputs`),
#: the words and precision of each row's display (`econ.lifecourse.status`) and the figure trace every row passes
#: (`econ.lifecourse.claims`).
FRAMEWORK_MODULES = ("econ.lifecourse.claims", "econ.lifecourse.status", "econ.lifetime.outputs")

_FAMILIES: list[tuple[str, tuple[Adapter, ...]]] = []
_IMPORT_FAILURES: list[tuple[str, Exception]] = []

# One import per family file, each on its own: a broken file is recorded and shown, never a failed run.
try:
    from econ.adapters import research_pediatric as _f_pediatric
    _FAMILIES.append(("research_pediatric", tuple(_f_pediatric.ADAPTERS)))
except Exception as _e:
    _IMPORT_FAILURES.append(("research_pediatric", _e))
try:
    from econ.adapters import research_dpyd as _f_dpyd
    _FAMILIES.append(("research_dpyd", tuple(_f_dpyd.ADAPTERS)))
except Exception as _e:
    _IMPORT_FAILURES.append(("research_dpyd", _e))
try:
    from econ.adapters import research_pgx as _f_pgx
    _FAMILIES.append(("research_pgx", tuple(_f_pgx.ADAPTERS)))
except Exception as _e:
    _IMPORT_FAILURES.append(("research_pgx", _e))
try:
    from econ.adapters import research_iron_cvd as _f_iron_cvd
    _FAMILIES.append(("research_iron_cvd", tuple(_f_iron_cvd.ADAPTERS)))
except Exception as _e:
    _IMPORT_FAILURES.append(("research_iron_cvd", _e))
try:
    from econ.adapters import research_alport as _f_alport
    _FAMILIES.append(("research_alport", tuple(_f_alport.ADAPTERS)))
except Exception as _e:
    _IMPORT_FAILURES.append(("research_alport", _e))
try:
    from econ.adapters import research_lifetime_timing as _f_lifetime_timing
    _FAMILIES.append(("research_lifetime_timing", tuple(_f_lifetime_timing.ADAPTERS)))
except Exception as _e:
    _IMPORT_FAILURES.append(("research_lifetime_timing", _e))
try:
    from econ.adapters import audit_validation_ledger as _f_validation
    _FAMILIES.append(("audit_validation_ledger", tuple(_f_validation.ADAPTERS)))
except Exception as _e:
    _IMPORT_FAILURES.append(("audit_validation_ledger", _e))
try:
    from econ.adapters import audit_models as _f_audit_models
    _FAMILIES.append(("audit_models", tuple(_f_audit_models.ADAPTERS)))
except Exception as _e:
    _IMPORT_FAILURES.append(("audit_models", _e))
try:
    from econ.adapters import audit_coverage as _f_audit_coverage
    _FAMILIES.append(("audit_coverage", tuple(_f_audit_coverage.ADAPTERS)))
except Exception as _e:
    _IMPORT_FAILURES.append(("audit_coverage", _e))
try:
    from econ.adapters import audit_pgx as _f_audit_pgx
    _FAMILIES.append(("audit_pgx", tuple(_f_audit_pgx.ADAPTERS)))
except Exception as _e:
    _IMPORT_FAILURES.append(("audit_pgx", _e))
_f_partner: Any = None
try:
    from econ.adapters import partner as _partner_module
    _f_partner = _partner_module
except Exception as _e:
    _IMPORT_FAILURES.append(("partner", _e))


def all_adapters() -> tuple[Adapter, ...]:
    """Every adapter of every family file that imported, in `ADAPTER_FILES` order."""
    order = {name: i for i, name in enumerate(ADAPTER_FILES)}
    return tuple(a for _, family in sorted(_FAMILIES, key=lambda f: order.get(f[0], len(order))) for a in family)


def import_failures() -> tuple[tuple[str, str], ...]:
    """(family file, reason) for each family file that failed to import."""
    return tuple((name, safe_reason(exc)) for name, exc in _IMPORT_FAILURES)


# ── one adapter ───────────────────────────────────────────────────────────────────────────────────────────────────────────

def _no_value(a: Adapter, status: str, reason: str, *, scope: str = "", used: bool = True) -> ResearchRow | AuditEntry:
    """A not-applicable or not-computed row (research) or entry (audit) for adapter `a`, listing its modules."""
    used_modules = a.modules if used else ()
    if a.tier == "audit":
        return AuditEntry(adapter=a.key, source_module=a.modules[0] if a.modules else "", title=a.title or a.key, status=status,
                          reason=reason, modules=a.modules, modules_used=used_modules)
    return no_value_row(adapter=a.key, source_module=a.modules[0] if a.modules else "", model_key=a.key, label=a.title or a.key,
                        status=status, reason=reason, modules=a.modules, modules_used=used_modules, scope=scope)


def _run_one(a: Adapter, facts: RunFacts, budget: Budget, log: Callable[[str], Any]) -> tuple[list[Any], float]:
    """(rows or entries, seconds) for one adapter; it never raises an `Exception`."""
    t0 = time.monotonic()
    out: list[Any]
    try:
        if not a.wired:
            out = [_no_value(a, NOT_COMPUTED, NOT_YET_WIRED, used=False)]
        else:
            app = a.applies(facts)
            if not isinstance(app, Applicability):
                raise TypeError(f"applies() returned {type(app).__name__}, not Applicability")
            if not app.applies:
                out = [_no_value(a, NOT_APPLICABLE, app.reason, scope=app.scope)]
            elif a.heavy and budget.exhausted():
                out = [_no_value(a, NOT_COMPUTED, f"the run-time budget ({budget.seconds:g} seconds) was reached first")]
            else:
                out = list(a.compute(facts, budget))
                wrong = [x for x in out if not isinstance(x, AuditEntry if a.tier == "audit" else ResearchRow)]
                if wrong:
                    raise TypeError(f"compute() returned {type(wrong[0]).__name__} for a {a.tier} adapter")
    except RowInvariantError as e:
        log(f"  WARNING: research model {a.key} not computed: a row broke a rule ({e})")
        out = [_no_value(a, NOT_COMPUTED, f"a row broke a rule: {safe_reason(e)}")]
    except Exception as e:      # never BaseException: EmissionDenied and KeyboardInterrupt still propagate
        log(f"  WARNING: research model {a.key} not computed ({type(e).__name__}: {e})")
        out = [_no_value(a, NOT_COMPUTED, safe_reason(e))]
    return out, round(time.monotonic() - t0, 4)


# ── the guards every row passes ───────────────────────────────────────────────────────────────────────────────────────────

def _production_keys(mt: Any) -> dict[str, Any]:
    """decision key -> its production row, over the modeled total's priced and held lists."""
    out = {}
    for lst in ("decisions", "conditional", "alternatives", "held_values", "other_beneficiaries"):
        for r in (mt or {}).get(lst) or ():
            if isinstance(r, dict) and r.get("decision"):
                out[str(r["decision"])] = r
    return out


def _texts(r: ResearchRow) -> list[str]:
    return [*(t for _, t in r.display), *(d.text for d in r.details), r.caveat, r.basis, r.reason]


def _untraced(r: ResearchRow) -> list[str]:
    """Figures the row prints (money, QALYs, percentages) that are not among its recorded figures (`econ.lifecourse.claims`)."""
    from econ.lifecourse.claims import extract_figures
    have = [abs(float(x)) for x in r.figures]
    bad = []
    for f in (g for text in _texts(r) for g in extract_figures(text)):
        digits = "".join(ch for ch in f["text"] if ch.isdigit() or ch == ".")
        try:
            v = abs(float(digits.strip(".")))
        except ValueError:
            continue
        if "thousand" in f["text"] or f["text"].rstrip().endswith(("k", "K")):
            v *= 1000
        elif "million" in f["text"] or f["text"].rstrip().endswith("M"):
            v *= 1_000_000
        if not any(abs(v - h) <= max(1.0, 1e-6 * h) for h in have):
            bad.append(f["text"])
    return bad


def _guard(rows: list[ResearchRow], facts: RunFacts, log: Callable[[str], Any]) -> list[ResearchRow]:
    """The headline guard, the production-duplicate guard and the figure trace, applied to every row."""
    from econ.lifetime.outputs import headline_only
    typed = [r.lifetime_result for r in rows if r.lifetime_result is not None]
    admitted = {id(x) for x in headline_only(typed)}
    prod = _production_keys(facts.modeled_total)
    out = []
    for r in rows:
        why = ""
        if r.lifetime_result is not None and id(r.lifetime_result) in admitted:
            why = "its typed lifetime result passed the headline gate; a research value never headlines"
        elif (r.decision_key and r.decision_key in prod and r.value is not None and r.quantity in USD_QUANTITIES
              and not r.alternative_to):
            why = (f"it restates a dollar value for the production row {r.decision_key}; a research row adds only what production "
                   "lacks, and a re-pricing by another method is marked as an alternative")
        elif r.status not in NO_VALUE_STATUSES and _untraced(r):
            why = f"it prints a figure it does not record ({', '.join(_untraced(r)[:3])})"
        if why:
            log(f"  WARNING: research model {r.model_key} not shown: {why}")
            r = no_value_row(adapter=r.adapter, source_module=r.source_module, model_key=r.model_key, label=r.label,
                             status=NOT_COMPUTED, reason=why, modules=r.modules or (r.source_module,),
                             modules_used=r.modules_used, genes=r.genes)
        out.append(r)
    return out


def _registry_row(reason: str) -> ResearchRow:
    return no_value_row(adapter="registry", source_module="econ.adapters.registry", model_key="registry",
                        label="Research-model registry", status=NOT_COMPUTED, reason=reason,
                        modules=("econ.adapters.registry",))


def _file_row(name: str, reason: str) -> ResearchRow:
    return no_value_row(adapter=f"file:{name}", source_module=f"econ.adapters.{name}", model_key=f"file:{name}",
                        label=f"Adapter file econ/adapters/{name}.py", status=NOT_COMPUTED,
                        reason=f"the adapter file failed to import ({reason})", modules=(f"econ.adapters.{name}",))


# ── the run ───────────────────────────────────────────────────────────────────────────────────────────────────────────────

def _result(rows: Sequence[ResearchRow], audits: Sequence[AuditEntry], timings: dict[str, float], budget: Budget,
            elapsed: float) -> ResearchEconomicsResult:
    used = set(FRAMEWORK_MODULES) | {m for r in rows for m in r.modules_used} | {m for a in audits for m in a.modules_used}
    by = {s: [r.as_dict() for r in rows if r.status == s] for s in (NOT_APPLICABLE, NOT_COMPUTED, DESCRIBES_MODEL)}
    return cast(ResearchEconomicsResult, {
        "schema": SCHEMA, "rows": [r.as_dict() for r in rows if r.status not in NO_VALUE_STATUSES],
        "not_applicable": by[NOT_APPLICABLE], "not_computed": by[NOT_COMPUTED], "model_notes": by[DESCRIBES_MODEL],
        "audits": [a.as_dict() for a in audits], "modules_used": sorted(used), "timings": dict(timings),
        "budget_seconds": float(budget.seconds), "elapsed_seconds": round(elapsed, 4)})


def run_all(facts: RunFacts, *, budget: Budget, log: Callable[[str], Any]) -> ResearchEconomicsResult:
    """Every adapter, isolated, for one genome: the `ResearchEconomicsResult` (`econ/contracts.py`). Never raises an
    `Exception`; `timings`, `budget_seconds` and `elapsed_seconds` are for the run log only and are never published."""
    t0 = time.monotonic()
    rows: list[ResearchRow] = []
    audits: list[AuditEntry] = []
    timings: dict[str, float] = {}
    try:
        for name, reason in import_failures():
            if name != PARTNER_FILE:
                log(f"  WARNING: research adapter file econ/adapters/{name}.py failed to import ({reason})")
                rows.append(_file_row(name, reason))
        adapters = all_adapters()
        seen: set[str] = set()
        for a in adapters:
            if a.key in seen:
                rows.append(_registry_row(f"two adapters share the key {a.key!r}; the second was not run"))
                continue
            seen.add(a.key)
            got, timings[a.key] = _run_one(a, facts, budget, log)
            rows += [x for x in got if isinstance(x, ResearchRow)]
            audits += [x for x in got if isinstance(x, AuditEntry)]
        rows = _guard(rows, facts, log)
    except Exception as e:      # the runner itself: one "registry" row, never a stopped run
        log(f"  WARNING: the research-model registry failed ({type(e).__name__}: {e})")
        rows, audits = [_registry_row(safe_reason(e))], []
    return _result(rows, audits, timings, budget, time.monotonic() - t0)


def run_partner(facts: RunFacts, *, log: Callable[[str], Any]) -> PartnerArtifacts:
    """The partner records (`econ/adapters/partner.py::build`), or why there are none. Never raises an `Exception`."""
    failed = dict(import_failures()).get(PARTNER_FILE)
    if failed or _f_partner is None:
        log(f"  WARNING: partner adapter econ/adapters/partner.py failed to import ({failed})")
        return PartnerArtifacts(status=NOT_COMPUTED, reason=f"the partner adapter failed to import ({failed})")
    try:
        pa = _f_partner.build(facts)
        if not isinstance(pa, PartnerArtifacts):
            raise TypeError(f"build() returned {type(pa).__name__}, not PartnerArtifacts")
        return pa
    except Exception as e:      # never BaseException
        log(f"  WARNING: partner records not built ({type(e).__name__}: {e})")
        return PartnerArtifacts(status=NOT_COMPUTED, reason=safe_reason(e), modules=getattr(_f_partner, "MODULES", ()))


def counts(result: Mapping[str, Any] | None) -> dict[str, int]:
    """How many values, not-applicable, not-computed, model-note rows and audit entries a result holds."""
    r = result or {}
    return {"values": len(r.get("rows") or ()), "not_applicable": len(r.get("not_applicable") or ()),
            "not_computed": len(r.get("not_computed") or ()), "model_notes": len(r.get("model_notes") or ()),
            "audits": len(r.get("audits") or ()),
            "not_yet_wired": sum(1 for x in [*(r.get("not_computed") or ()), *(r.get("audits") or ())]
                                 if x.get("reason") == NOT_YET_WIRED)}

