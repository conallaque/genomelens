# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The row types every research-model and audit adapter returns, the rules a row must keep, and the adapter type itself.

Layer: L2 economics. Plain data: nothing here reads a run or renders a page. A `ResearchRow` is one research-model output for
this genome (a value, or why there is none); an `AuditEntry` is one model-audit result (it describes GenomeLens's models, not the
person); `PartnerArtifacts` carries the partner records a run writes beside its reports, never inside them. Each row checks its own
invariants when it is built (`RowInvariantError`), and the registry (`econ/adapters/registry.py`) turns a row that fails one into a
"not computed: <the rule it broke>" row, so a broken model shows its reason instead of a figure. The rules:

- a row with a value carries the research caveat (`RESEARCH_CAVEAT`) beside its own reason, and a model-grade line;
- a dollar row is in the price year (`params.PRICE_YEAR`, decision D-038) or shows no dollar and says why;
- a person-perspective dollar row (the insurer's cost not netted) carries the insurer's cost and the net benefit at full cost;
- a population row (per person tested, per newborn, a cohort) and a non-monetary row (a probability, a frequency, a state) never
  reach the main report, and neither does an alternative re-pricing of a decision production already prices (project, Phase 9);
- a row the engine never headlines (`modeled_total.NOT_HEADLINED`) carries that refusal; a held row (decision D-006) says
  "Not clinically supported:" first; a not-applicable, not-computed or model-note row has no value.

None of these rows enters a total or a headline: the row has no headline field, and nothing that builds a total reads these types.
"""
from __future__ import annotations

import re
import time
from collections.abc import Callable, Sequence
from dataclasses import dataclass, field
from typing import Any, Literal

#: Printed beside every research value, on every surface.
RESEARCH_CAVEAT = ("Research model, not clinically supported: shown beside its reason, never added to any total or headline.")
#: The first words of a held row's caveat (decision D-006: shown, not priced).
HELD_PREFIX = "Not clinically supported:"
#: The reason a pre-registered adapter gives until its batch wires it.
NOT_YET_WIRED = "not yet wired"

# quantities
NMB_PERSON, NMB_FULL_COST, NMB, QALY, COST = "NMB_PERSON", "NMB_FULL_COST", "NMB", "QALY", "COST"
PROBABILITY, FREQUENCY, COUNT, STATE = "PROBABILITY", "FREQUENCY", "COUNT", "STATE"
QUANTITIES = (NMB_PERSON, NMB_FULL_COST, NMB, QALY, COST, PROBABILITY, FREQUENCY, COUNT, STATE)
USD_QUANTITIES = frozenset({NMB_PERSON, NMB_FULL_COST, NMB, COST})
#: the quantities the main report's "Other modeled values" may show (economic values; conflict 6 of the design)
MAIN_QUANTITIES = USD_QUANTITIES | {QALY}

# statuses
COMPUTED, CONDITIONAL, HELD = "computed", "conditional", "held_not_supported"
NOT_APPLICABLE, NOT_COMPUTED, DESCRIBES_MODEL = "not_applicable", "not_computed", "describes_model"
STATUSES = (COMPUTED, CONDITIONAL, HELD, NOT_APPLICABLE, NOT_COMPUTED, DESCRIBES_MODEL)
NO_VALUE_STATUSES = frozenset({NOT_APPLICABLE, NOT_COMPUTED, DESCRIBES_MODEL})

# perspectives
PERSON = "person (insurer's cost not netted)"
PAYER = "healthcare payer"
RELATIVES = "relatives"
CHILD = "prospective child"
POPULATION = "population (per person tested)"
PERSPECTIVES = ("", PERSON, PAYER, RELATIVES, CHILD, POPULATION)

# audit figure kinds
AUDIT_COUNT, AUDIT_SHARE, AUDIT_USD_MODEL, AUDIT_USD_POPULATION = "count", "share", "usd_model_level", "usd_population"
AUDIT_KINDS = (AUDIT_COUNT, AUDIT_SHARE, AUDIT_USD_MODEL, AUDIT_USD_POPULATION)
AUDIT_SCOPES = ("describes the models", "describes the models; counts scoped to this run")


class RowInvariantError(ValueError):
    """A row that breaks one of the rules above. The registry shows it as "not computed" with this message."""


def price_year() -> int:
    from econ.parameters.params import PRICE_YEAR as _year
    return int(_year)


def headline_refusal(key: str | None) -> str | None:
    """`modeled_total.NOT_HEADLINED_REASON` for a key the engine never headlines (RPE65, AADC, MLD gene therapy), else None."""
    from econ.totals.modeled_total import NOT_HEADLINED, NOT_HEADLINED_REASON
    return NOT_HEADLINED_REASON if key and key in NOT_HEADLINED else None


def restate_usd(value: float, from_year: int) -> float:
    """`value` US dollars of `from_year`, in price-year dollars (CPI-U medical care, `econ.parameters.currency`; decision D-038)."""
    from econ.parameters.currency import inflate_usd
    return inflate_usd(float(value), int(from_year), price_year())


def grade(row_key: str) -> dict[str, str]:
    """The model-grade line for a row: the pediatric registry's graded line, a validation-record line, or the generic research line
    (`econ/qualification/grade_labels.py`)."""
    from econ.qualification import grade_labels as G
    rec = G.label(str(row_key or ""), research=True) or {}
    return {"line": str(rec.get("line") or G.GENERIC_LINE), "level": str(rec.get("level") or G.RESEARCH_TIER)}


_PATH = re.compile(r"(?:[A-Za-z]:\\|/)(?:Users|home|private|tmp|var|opt|Volumes)[^\s'\"]*")


def safe_reason(exc: BaseException, limit: int = 160) -> str:
    """An exception as a reason a page may print: its type and message, with local paths removed, dollar signs spelled out (a page
    may print no unanchored dollar figure) and the length capped. The full text goes to the run log, not the page."""
    msg = _PATH.sub("<path>", str(exc)).replace("$", "USD ")
    msg = " ".join(msg.split())
    return f"{type(exc).__name__}: {msg[:limit]}" if msg else type(exc).__name__


def usd_text(value: float, step: int | None = None, *, low: float | None = None, high: float | None = None) -> tuple[str, float]:
    """(text, the figure shown) for a research dollar figure, at the precision its uncertainty allows
    (`econ.lifecourse.status.display_step`: a figure whose range spans tens of thousands is not printed to the dollar)."""
    from econ.lifecourse.status import display_step, fmt_money
    s = step or display_step(float(value), low, high)
    shown = float(int(round(float(value) / s) * s))
    return fmt_money(float(value), step=s), (shown or float(s))


def exact_usd_text(value: float) -> tuple[str, float]:
    """(text, figure) in whole dollars, exactly as the engine's own rows print it (`core.format.money`): for a figure the row only
    cross-references, such as the insurer's cost of the row in section B."""
    from core.format import money
    return money(float(value)), float(round(float(value)))


@dataclass(frozen=True)
class Detail:
    """One more line of a row (a driver, a scenario, a component), with every figure it prints."""

    label: str
    text: str
    figures: tuple[float, ...] = ()

    def as_dict(self) -> dict[str, Any]:
        return {"label": self.label, "text": self.text, "figures": list(self.figures)}


@dataclass(frozen=True)
class Applicability:
    """Whether a model can run for this genome. `scope` "person": it does not apply to this genome; "model": it cannot apply to
    any genome today (no sourced input exists, or the screen cannot read the genotype class)."""

    applies: bool
    reason: str = ""
    scope: Literal["person", "model"] = "person"

    def __post_init__(self) -> None:
        if not self.applies and not self.reason.strip():
            raise RowInvariantError("a model that does not apply must say why")
        if self.scope not in ("person", "model"):
            raise RowInvariantError(f"applicability scope {self.scope!r}")


@dataclass(frozen=True)
class ResearchRow:
    """One research-model output for this genome, or the reason there is none (see the module docstring for the rules)."""

    adapter: str
    source_module: str
    model_key: str
    label: str
    quantity: str
    status: str = COMPUTED
    decision_key: str | None = None
    genes: tuple[str, ...] = ()
    value: float | None = None
    units: str = ""
    low: float | None = None
    high: float | None = None
    interval_kind: str = ""
    price_year: int | None = None
    perspective: str = ""
    payer_cost: float | None = None
    nmb_full_cost: float | None = None
    caveat: str = ""
    basis: str = ""
    reason: str = ""
    sources: tuple[str, ...] = ()
    model_grade: str = ""
    model_grade_level: str = ""
    headline_refused: str | None = None
    alternative_to: str | None = None
    main_report: bool = False
    applicability_scope: str = ""
    modules: tuple[str, ...] = ()
    modules_used: tuple[str, ...] = ()
    details: tuple[Detail, ...] = ()
    display: tuple[tuple[str, str], ...] = ()
    figures: tuple[float, ...] = ()
    #: a typed lifetime result (`econ.lifetime.outputs`) behind the row, for the registry's headline guard; never serialized
    lifetime_result: Any = field(default=None, compare=False, repr=False)

    def __post_init__(self) -> None:
        for problem in _row_problems(self):
            raise RowInvariantError(f"{self.model_key}: {problem}")

    @property
    def has_value(self) -> bool:
        return self.value is not None or self.low is not None or self.high is not None

    @property
    def kind(self) -> str:
        return "alternative" if self.alternative_to else "research"

    def as_dict(self) -> dict[str, Any]:
        d: dict[str, Any] = {
            "adapter": self.adapter, "source_module": self.source_module, "model_key": self.model_key,
            "decision_key": self.decision_key, "label": self.label, "genes": list(self.genes), "quantity": self.quantity,
            "value": self.value, "units": self.units, "low": self.low, "high": self.high, "interval_kind": self.interval_kind,
            "price_year": self.price_year, "perspective": self.perspective, "payer_cost": self.payer_cost,
            "nmb_full_cost": self.nmb_full_cost, "status": self.status, "caveat": self.caveat, "basis": self.basis,
            "reason": self.reason, "sources": list(self.sources), "model_grade": self.model_grade,
            "model_grade_level": self.model_grade_level, "headline_refused": self.headline_refused,
            "alternative_to": self.alternative_to, "main_report": self.main_report, "kind": self.kind,
            "population": self.perspective == POPULATION, "applicability_scope": self.applicability_scope,
            "modules": list(self.modules), "modules_used": list(self.modules_used),
            "details": [x.as_dict() for x in self.details], "display": dict(self.display), "figures": list(self.figures)}
        if self.has_value:
            d["research_caveat"] = RESEARCH_CAVEAT
        return d


def _row_problems(r: ResearchRow) -> list[str]:
    """Every rule `r` breaks (an empty list when it keeps them all)."""
    out = []
    if r.status not in STATUSES:
        out.append(f"unknown status {r.status!r}")
    if r.quantity not in QUANTITIES:
        out.append(f"unknown quantity {r.quantity!r}")
    if r.perspective not in PERSPECTIVES:
        out.append(f"unknown perspective {r.perspective!r}")
    if r.status in NO_VALUE_STATUSES:
        if r.has_value or r.payer_cost is not None or r.nmb_full_cost is not None:
            out.append(f"a {r.status} row shows no value")
        if not r.reason.strip():
            out.append(f"a {r.status} row gives its reason")
        if r.status != DESCRIBES_MODEL and not r.modules:
            out.append("a not-applicable or not-computed row lists the adapter's modules")
    if r.low is not None and r.high is not None and r.low > r.high:
        out.append(f"inverted interval [{r.low}, {r.high}]")
    if r.has_value:
        out += _value_problems(r)
    if r.main_report:
        out += _main_report_problems(r)
    refused = headline_refusal(r.decision_key) or headline_refusal(r.model_key)
    if refused and r.headline_refused != refused:
        out.append("a row the engine never headlines carries the refusal (modeled_total.NOT_HEADLINED_REASON)")
    return out


def _value_problems(r: ResearchRow) -> list[str]:
    out = []
    if not r.caveat.strip():
        out.append("a value is shown beside its own reason (caveat)")
    if not r.model_grade.strip():
        out.append("a value carries a model-grade line")
    if r.status == HELD and not r.caveat.startswith(HELD_PREFIX):
        out.append(f"a held row's caveat starts {HELD_PREFIX!r} (D-006)")
    if r.quantity in USD_QUANTITIES:
        if r.price_year != price_year():
            out.append(f"a dollar figure is in {price_year()} dollars (D-038), not {r.price_year}")
        if r.perspective == PERSON and (r.payer_cost is None or r.nmb_full_cost is None):
            out.append("a person-perspective value carries the insurer's cost and the net benefit at full cost")
        if r.value == 0:
            out.append("a dollar zero says what kind of zero it is: give a reason and no figure")
    if not r.display:
        out.append("a value carries its display text")
    return out


def _main_report_problems(r: ResearchRow) -> list[str]:
    out = []
    if r.alternative_to:
        out.append("an alternative re-pricing of a production decision never reaches the main report (owner, Phase 9)")
    if r.perspective == POPULATION:
        out.append("a population-level value never reaches the main report")
    if r.quantity not in MAIN_QUANTITIES:
        out.append(f"a {r.quantity} row stays in the economics report's research section")
    if r.status in NO_VALUE_STATUSES:
        out.append("only a value reaches the main report's list")
    return out


def no_value_row(*, adapter: str, source_module: str, model_key: str, label: str, status: str, reason: str,
                 modules: Sequence[str], modules_used: Sequence[str] = (), scope: str = "", genes: Sequence[str] = (),
                 quantity: str = STATE) -> ResearchRow:
    """A not-applicable, not-computed or model-note row: the model, why it shows no value, and the modules behind it. Its value
    reads as words, never as $0 (`econ.lifecourse.status`)."""
    from econ.lifecourse.status import ZERO_WORDS, ZeroKind
    words = {NOT_APPLICABLE: ZERO_WORDS[ZeroKind.NOT_APPLICABLE], NOT_COMPUTED: "not computed",
             DESCRIBES_MODEL: "describes the model, not this genome"}.get(status, status)
    return ResearchRow(adapter=adapter, source_module=source_module, model_key=model_key, label=label, quantity=quantity,
                       status=status, reason=reason, modules=tuple(modules), modules_used=tuple(modules_used),
                       applicability_scope=scope, genes=tuple(genes), display=(("value", words),))


@dataclass(frozen=True)
class AuditTable:
    """A table an audit entry prints (collapsible when long). Text only: a dollar amount in an audit is an `AuditFigure`, which
    carries its price year."""

    columns: tuple[str, ...]
    rows: tuple[tuple[str, ...], ...]
    caption: str = ""
    collapsible: bool = True

    def __post_init__(self) -> None:
        if any(len(r) != len(self.columns) for r in self.rows):
            raise RowInvariantError("every audit table row has one cell per column")
        if any("$" in c for r in self.rows for c in r) or any("$" in c for c in self.columns):
            raise RowInvariantError("an audit table holds no dollar figure: a dollar is an AuditFigure with its price year")

    def as_dict(self) -> dict[str, Any]:
        return {"columns": list(self.columns), "rows": [list(r) for r in self.rows], "caption": self.caption,
                "collapsible": self.collapsible}


@dataclass(frozen=True)
class AuditFigure:
    """One figure of an audit entry: a count, a share (0 to 1), or a model-level or population dollar figure in the price year."""

    kind: str
    label: str
    value: float
    price_year: int | None = None

    def __post_init__(self) -> None:
        if self.kind not in AUDIT_KINDS:
            raise RowInvariantError(f"unknown audit figure kind {self.kind!r}")
        if self.kind == AUDIT_SHARE and not 0.0 <= float(self.value) <= 1.0:
            raise RowInvariantError(f"a share is between 0 and 1, not {self.value}")
        if self.kind in (AUDIT_USD_MODEL, AUDIT_USD_POPULATION) and self.price_year != price_year():
            raise RowInvariantError(f"an audit dollar figure is in {price_year()} dollars (D-038), not {self.price_year}")

    def as_dict(self) -> dict[str, Any]:
        return {"kind": self.kind, "label": self.label, "value": self.value, "price_year": self.price_year}


@dataclass(frozen=True)
class AuditEntry:
    """One model-audit result for the main report's appendix. It describes GenomeLens's models, not the person."""

    adapter: str
    source_module: str
    title: str
    summary: str = ""
    figures: tuple[AuditFigure, ...] = ()
    table: AuditTable | None = None
    status: str = COMPUTED
    scope: str = AUDIT_SCOPES[0]
    reason: str = ""
    modules: tuple[str, ...] = ()
    modules_used: tuple[str, ...] = ()

    def __post_init__(self) -> None:
        if self.status not in (COMPUTED, NOT_COMPUTED, NOT_APPLICABLE):
            raise RowInvariantError(f"{self.adapter}: audit status {self.status!r}")
        if self.scope not in AUDIT_SCOPES:
            raise RowInvariantError(f"{self.adapter}: audit scope {self.scope!r}")
        if self.status != COMPUTED and (self.figures or self.table is not None or not self.reason.strip()):
            raise RowInvariantError(f"{self.adapter}: an audit that did not run shows only its reason")

    def as_dict(self) -> dict[str, Any]:
        return {"adapter": self.adapter, "source_module": self.source_module, "title": self.title, "summary": self.summary,
                "figures": [f.as_dict() for f in self.figures], "table": self.table.as_dict() if self.table else None,
                "status": self.status, "scope": self.scope, "reason": self.reason, "modules": list(self.modules),
                "modules_used": list(self.modules_used)}


@dataclass(frozen=True)
class PartnerArtifacts:
    """The partner records of a run (`econ/adapters/partner.py`): written as their own files beside the reports by stage 26, never
    inside the personal report or its payload. `export_json` is the validated `partner_export.json` text; `summary` the record the
    partner summary page renders."""

    status: str = NOT_COMPUTED
    reason: str = NOT_YET_WIRED
    export_json: str | None = None
    export_v2_json: str | None = None       # the validated `partner_export_v2.json` text (C15)
    summary: Any = None
    modules: tuple[str, ...] = ()
    modules_used: tuple[str, ...] = ()


@dataclass(frozen=True)
class Budget:
    """The run-time budget: past `seconds`, heavy adapters are skipped with a reason; every draw count goes through `draws`."""

    seconds: float = 30.0
    max_draws: int = 10_000
    started: float = field(default_factory=time.monotonic)

    def elapsed(self) -> float:
        return time.monotonic() - self.started

    def exhausted(self) -> bool:
        return self.elapsed() > self.seconds

    def draws(self, n: int) -> int:
        """`n` capped at `max_draws` (at least 1)."""
        return max(1, min(int(n), int(self.max_draws)))


@dataclass(frozen=True)
class Adapter:
    """One research model or audit, as the registry runs it.

    `modules` names every econ module it calls, libraries included (`tests/structure/test_econ_reach_coverage.py` requires each of
    the non-production econ modules to be named by some adapter). `applies` decides whether it can run for this genome; `compute`
    returns its rows (research) or entries (audit). `heavy` adapters are skipped once the budget is spent. `wired` False marks a
    pre-registered adapter that a later batch has not filled in yet: it shows "not computed: not yet wired" and reaches no report.
    """

    key: str
    tier: Literal["research", "audit"]
    modules: tuple[str, ...]
    applies: Callable[[Any], Applicability]
    compute: Callable[[Any, Budget], Sequence[ResearchRow] | Sequence[AuditEntry]]
    title: str = ""
    heavy: bool = False
    wired: bool = True


def _always(_facts: Any) -> Applicability:
    return Applicability(True)


def _nothing(_facts: Any, _budget: Budget) -> Sequence[ResearchRow]:
    return ()


def stub(key: str, tier: Literal["research", "audit"], title: str, modules: Sequence[str]) -> Adapter:
    """A pre-registered adapter its batch has not wired yet. It imports nothing; the registry shows it as "not computed: not yet
    wired" with its modules declared, and none of them counts as having reached a report."""
    return Adapter(key=key, tier=tier, title=title, modules=tuple(modules), applies=_always, compute=_nothing, wired=False)
