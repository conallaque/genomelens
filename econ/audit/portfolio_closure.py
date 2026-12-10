# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Whether all 36 economic pathways reach a defensible endpoint.

WHAT 36/36 MEANS, AND WHAT IT DOES NOT. It does not mean 36 dollar
figures, 36 positive net benefits, or 36 survival gains. It means 36
evaluated, 36 terminally adjudicated, and nothing left sitting in
`UNRESOLVED`, `UNKNOWN`, a generic `MODEL_GAP`, a silent drop or a
fake zero. A refusal is a completed pathway, not a failed one --
provided the refusal itself carries provenance and says specifically
what could not be established.

GENERATED FROM THE CANONICAL REGISTRY, NEVER MAINTAINED BESIDE IT.
The 36 rows come from `econ.audit.validation_matrix.rows()`. A second
hand-kept list of pathways is the drift this repository has already
been bitten by twice -- a ledger disjoint from its live surface, and
two mortality authorities disagreeing about one file. So this module
reads the registry and layers closure fields on top; if the registry
changes, the count assertion fails rather than the two quietly
diverging.

TERMINAL COVERAGE AND NUMERIC COVERAGE ARE DIFFERENT NUMBERS and are
reported separately on purpose. Saying "36/36 validated" invites the
reading that there are 36 monetary estimates. There are not. The
honest statement is 36/36 terminally adjudicated, of which some
specific and much smaller number carry a defensible numeric economic
output.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.portfolio_closure` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.portfolio_closure"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "portfolio_closure", _sys.modules[__name__])

from collections import Counter
from dataclasses import dataclass, field
from enum import Enum

EXPECTED_TOTAL = 40   # 38 until B17 split the CYP2D6 finding in two (batch 2 adds two rows); 36 until the DPYD production row (2026-10-15) added its two rows


class TerminalClass(str, Enum):
    """The canonical portfolio taxonomy. Seven classes, all terminal."""

    VALIDATED_NUMERIC = "VALIDATED_NUMERIC"
    VALIDATED_COMPOSED = "VALIDATED_COMPOSED"
    VALIDATED_CONDITIONAL = "VALIDATED_CONDITIONAL"
    VALIDATED_SCENARIO = "VALIDATED_SCENARIO"
    VALIDATED_REPRODUCTIVE_COST_CONSEQUENCE = (
        "VALIDATED_REPRODUCTIVE_COST_CONSEQUENCE")
    VALIDATED_NOT_APPLICABLE = "VALIDATED_NOT_APPLICABLE"
    VALIDATED_REFUSAL = "VALIDATED_REFUSAL"

    @property
    def is_terminal(self) -> bool:
        return True

    @property
    def carries_a_numeric_economic_output(self) -> bool:
        """Only these two are monetary estimates anyone may quote.

        CONDITIONAL and SCENARIO results are real and publishable in
        their own frames and are not numeric coverage: a headline drops
        the condition that makes them true.
        """
        return self in (TerminalClass.VALIDATED_NUMERIC,
                        TerminalClass.VALIDATED_COMPOSED)


#: Legacy names RECONCILED, not renamed. The production registry
#: predates this taxonomy, and rewriting its strings would break the
#: emitted artifacts that already cite them.
_LEGACY_TO_CANONICAL: dict[str, TerminalClass] = {
    "VALIDATED_NUMERIC": TerminalClass.VALIDATED_NUMERIC,
    "VALIDATED_COMPOSED": TerminalClass.VALIDATED_COMPOSED,
    "VALIDATED_CONDITIONAL": TerminalClass.VALIDATED_CONDITIONAL,
    "VALIDATED_SCENARIO": TerminalClass.VALIDATED_SCENARIO,
    "VALIDATED_REPRODUCTIVE_COST_CONSEQUENCE":
        TerminalClass.VALIDATED_REPRODUCTIVE_COST_CONSEQUENCE,
    # The registry's own longer name for the same class.
    "VALIDATED_NOT_ECONOMICALLY_APPLICABLE":
        TerminalClass.VALIDATED_NOT_APPLICABLE,
    "VALIDATED_NOT_APPLICABLE": TerminalClass.VALIDATED_NOT_APPLICABLE,
    "VALIDATED_REFUSAL": TerminalClass.VALIDATED_REFUSAL,
}

#: States that are NOT terminal. A row landing here is unfinished, and
#: the portfolio counter must not include it.
NON_TERMINAL = frozenset({"UNRESOLVED", "UNKNOWN", "MODEL_GAP", "PARTIAL",
                          "EVIDENCE_GAP", "TODO", ""})


class ModelFamily(str, Enum):
    """Which reusable engine a pathway belongs to.

    Ten families, not thirty-six bespoke engines. A pathway that fits
    none of these is the only justification for a fourth archetype.
    """

    LIFETIME_CANCER = "LIFETIME_CANCER"
    CHRONIC_CARDIOVASCULAR = "CHRONIC_CARDIOVASCULAR"
    PGX_ACUTE_TOXICITY = "PGX_ACUTE_TOXICITY"
    PGX_CHRONIC_TREATMENT = "PGX_CHRONIC_TREATMENT"
    DIRECT_PUBLISHED_ECONOMIC_MODEL = "DIRECT_PUBLISHED_ECONOMIC_MODEL"
    REPRODUCTIVE_COST_CONSEQUENCE = "REPRODUCTIVE_COST_CONSEQUENCE"
    COST_CONSEQUENCE = "COST_CONSEQUENCE"
    INFORMATION_VALUE = "INFORMATION_VALUE"
    VALIDATED_REFUSAL = "VALIDATED_REFUSAL"
    NOT_APPLICABLE = "NOT_APPLICABLE"

    @property
    def uses_the_lifetime_engine(self) -> bool:
        """Not everything should. Forcing a lifetime survival model onto
        an acute toxicity pathway would invent a mortality chain."""
        return self in (ModelFamily.LIFETIME_CANCER,
                        ModelFamily.CHRONIC_CARDIOVASCULAR)


class Blocker(str, Enum):
    """Why a row is not yet at its target class. No generic option."""

    GENOMIC_EVIDENCE = "GENOMIC_EVIDENCE"
    CLINICAL_EFFECT = "CLINICAL_EFFECT"
    BASELINE_RISK = "BASELINE_RISK"
    COMPARATOR = "COMPARATOR"
    ATTRIBUTION = "ATTRIBUTION"
    MORTALITY = "MORTALITY"
    UTILITY = "UTILITY"
    COST = "COST"
    TRANSPORTABILITY = "TRANSPORTABILITY"
    UNCERTAINTY = "UNCERTAINTY"
    DOUBLE_COUNTING = "DOUBLE_COUNTING"
    MODEL_IMPLEMENTATION = "MODEL_IMPLEMENTATION"
    SOURCE_ACCESS = "SOURCE_ACCESS"


class NextAction(str, Enum):
    """What would move the row. Makes the matrix executable."""

    RESEARCH_PRIMARY_SOURCE = "RESEARCH_PRIMARY_SOURCE"
    RECONSTRUCT_MODEL = "RECONSTRUCT_MODEL"
    RESOLVE_REGISTRY_CONFLICT = "RESOLVE_REGISTRY_CONFLICT"
    BUILD_ARCHETYPE_PRIMITIVE = "BUILD_ARCHETYPE_PRIMITIVE"
    VALIDATE_COMPARATOR = "VALIDATE_COMPARATOR"
    TRANSFERABILITY_ASSESSMENT = "TRANSFERABILITY_ASSESSMENT"
    TERMINAL_REFUSAL_REVIEW = "TERMINAL_REFUSAL_REVIEW"
    NONE_TERMINAL = "NONE_TERMINAL"


class Provenance(str, Enum):
    """How a numeric row's model was obtained."""

    DIRECT_PUBLISHED = "DIRECT_PUBLISHED"
    SYNTHESIZED = "SYNTHESIZED"
    COMPOSED = "COMPOSED"
    SCENARIO = "SCENARIO"
    NOT_NUMERIC = "NOT_NUMERIC"


#: Registry `model_type` -> reusable family. Mapped rather than
#: inferred from strings, so a new model_type fails loudly instead of
#: silently defaulting into a family it does not belong to.
_MODEL_TYPE_TO_FAMILY: dict[str, ModelFamily] = {
    "ISCHEMIC_EVENT_AVOIDANCE + BLEEDING_TRADEOFF":
        ModelFamily.PGX_CHRONIC_TREATMENT,
    "TOXICITY_AVOIDANCE": ModelFamily.PGX_ACUTE_TOXICITY,
    "BLEEDING_THROMBOSIS_TRADEOFF": ModelFamily.PGX_CHRONIC_TREATMENT,
    "RESPONSE_REMISSION": ModelFamily.PGX_CHRONIC_TREATMENT,
    "THERAPEUTIC_TARGET_ATTAINMENT": ModelFamily.PGX_CHRONIC_TREATMENT,
    "PATHWAY_INTEGRATED": ModelFamily.CHRONIC_CARDIOVASCULAR,
    "ENHANCED_SCREENING_AND_RISK_REDUCTION": ModelFamily.LIFETIME_CANCER,
    "SCENARIO": ModelFamily.COST_CONSEQUENCE,
    "REFUSED": ModelFamily.VALIDATED_REFUSAL,
    "NOT_APPLICABLE": ModelFamily.NOT_APPLICABLE,
    "REPRODUCTIVE_COST_CONSEQUENCE":
        ModelFamily.REPRODUCTIVE_COST_CONSEQUENCE,
}


@dataclass(frozen=True)
class ClosureRow:
    """One pathway's closure state, layered onto the canonical row."""

    finding_id: str
    finding: str
    gene: str
    clinical_pathway_id: str
    economic_pathway_id: str
    terminal_class: TerminalClass
    model_family: ModelFamily
    provenance: Provenance
    delta_ly_estimable: bool
    delta_qaly_estimable: bool
    delta_cost_estimable: bool
    nmb_estimable: bool
    blockers: tuple[Blocker, ...]
    next_actions: tuple[NextAction, ...]
    refusal_reason: str = ""
    notes: tuple[str, ...] = field(default_factory=tuple)

    @property
    def is_terminal(self) -> bool:
        return self.terminal_class.is_terminal

    @property
    def carries_numeric(self) -> bool:
        return self.terminal_class.carries_a_numeric_economic_output

    @property
    def has_aggregation_identity(self) -> bool:
        """One outcome, one credit. A row without both ids cannot be
        shown not to double count."""
        return bool(self.clinical_pathway_id and self.economic_pathway_id)

    def defects(self) -> tuple[str, ...]:
        """Ways this row would fail the portfolio gate."""
        bad: list[str] = []
        if not self.has_aggregation_identity:
            bad.append("missing aggregation identity")
        if (self.terminal_class is TerminalClass.VALIDATED_REFUSAL
                and len(self.refusal_reason) < 40):
            # "insufficient evidence" is not a refusal; it is a shrug.
            bad.append("refusal without a specific, provenanced reason")
        if self.carries_numeric and self.provenance is Provenance.NOT_NUMERIC:
            bad.append("numeric class with no model provenance")
        if self.nmb_estimable and not (self.delta_qaly_estimable
                                       and self.delta_cost_estimable):
            # NMB = WTP x dQALY - dCost. Without both terms it is some
            # other construct wearing the name.
            bad.append("NMB claimed without both of its components")
        if not self.is_terminal and not self.blockers:
            bad.append("non-terminal with no named blocker")
        if self.blockers and not self.next_actions:
            bad.append("blocker with no next action")
        return tuple(bad)


#: Adjudicated endpoints that supersede the registry's own class. The
#: registry records the evidence; an adjudication records what was
#: CONCLUDED from it, and the conclusion governs the portfolio counter.
_ENDPOINT_TO_CLASS = {
    "VALIDATED_REFUSAL": "VALIDATED_REFUSAL",
    "VALIDATED_SCENARIO_NUMERIC": "VALIDATED_SCENARIO",
    "VALIDATED_CONDITIONAL_NUMERIC": "VALIDATED_CONDITIONAL",
    "VALIDATED_REPRODUCTIVE_COST_CONSEQUENCE_NUMERIC":
        "VALIDATED_REPRODUCTIVE_COST_CONSEQUENCE",
    "ABSORBED_AS_ALTERNATE": None,      # keeps its registry class
}


def _adjudicated_class(pathway: str, raw: str) -> str:
    from econ.pathways.open_pathway_adjudication import adjudication
    adj = adjudication(pathway)
    if adj is None:
        return raw
    return _ENDPOINT_TO_CLASS.get(adj.endpoint.value) or raw


def _terminal_class(raw: str) -> TerminalClass:
    if raw in NON_TERMINAL:
        raise ValueError(
            f"registry row carries non-terminal status {raw!r}. The "
            f"portfolio counter must not include it; adjudicate it first.")
    try:
        return _LEGACY_TO_CANONICAL[raw]
    except KeyError:
        raise ValueError(
            f"unmapped terminal status {raw!r}. Reconcile it into the "
            f"canonical taxonomy rather than adding an eighth class.")


def _family(model_type: str) -> ModelFamily:
    try:
        return _MODEL_TYPE_TO_FAMILY[model_type]
    except KeyError:
        raise ValueError(
            f"model_type {model_type!r} maps to no reusable family. Either "
            f"map it or justify a new archetype -- do not let it default.")


def _provenance(row: dict, tc: TerminalClass) -> Provenance:
    if tc in (TerminalClass.VALIDATED_REFUSAL,
              TerminalClass.VALIDATED_NOT_APPLICABLE):
        return Provenance.NOT_NUMERIC
    if tc is TerminalClass.VALIDATED_SCENARIO:
        return Provenance.SCENARIO
    if tc is TerminalClass.VALIDATED_COMPOSED:
        return Provenance.COMPOSED
    ext = (row.get("external_validation") or "")
    return (Provenance.DIRECT_PUBLISHED if "DIRECT" in ext.upper()
            else Provenance.SYNTHESIZED)


def _estimable(row: dict, key: str) -> bool:
    v = row.get(key)
    return v is not None and v != ""


def _blockers_for(row: dict, tc: TerminalClass) -> tuple[Blocker, ...]:
    """Derived from the registry's own validation columns.

    A refusal is terminal and still carries the blocker that caused
    it -- that is what makes the refusal specific rather than a shrug,
    and what tells a future reviewer whether new evidence could reopen
    it.
    """
    b: list[Blocker] = []
    eff = (row.get("intervention_effect_source") or "").upper()
    if "NOT_FOUND" in eff or "UNSOURCED" in eff or "NOT_ESTABLISHED" in eff:
        b.append(Blocker.CLINICAL_EFFECT)
    if "UNSOURCED" in (row.get("cost_source") or "").upper():
        b.append(Blocker.COST)
    if "UNSOURCED" in (row.get("utility_source") or "").upper():
        b.append(Blocker.UTILITY)
    if "UNSOURCED" in (row.get("mortality_source") or "").upper() \
            or "NOT_FOUND" in (row.get("mortality_source") or "").upper():
        b.append(Blocker.MORTALITY)
    ext = (row.get("external_validation") or "").upper()
    if "NOT_COMPARABLE" in ext or "NOT_TRANSFER" in ext:
        b.append(Blocker.TRANSPORTABILITY)
    # UNCERTAINTY IS DERIVED FROM THE FIELD, NOT ASSUMED FROM THE CLASS.
    # This previously appended UNCERTAINTY to any scenario row that had
    # no other blocker -- a placeholder, not a finding. It made seven
    # rows look blocked on missing uncertainty when both scenario
    # pathways carry populated uncertainty: one reports the share of
    # simulations favoring surgery, the other reports that a trial's
    # primary endpoint was not significant. A dashboard that invents a
    # blocker sends research at work that does not exist.
    unc = (row.get("uncertainty") or "").strip().upper()
    if not unc or unc in ("NA", "N/A", "NONE", "UNSOURCED", "NOT_REPORTED"):
        b.append(Blocker.UNCERTAINTY)

    # ADJUDICATIONS RETIRE BLOCKERS AUTOMATICALLY. A terminal decision
    # recorded elsewhere must clear the derived blocker without anyone
    # editing a count -- otherwise the dashboard keeps advertising work
    # that has already been concluded, which is how two of these five
    # came to look open when their research was finished.
    from econ.pathways.open_pathway_adjudication import adjudication
    adj = adjudication(row.get("economic_pathway_id", ""))
    if adj is not None:
        retired = set(adj.retires_blockers)
        b = [x for x in b if x.value not in retired]
    return tuple(dict.fromkeys(b))


def _actions_for(blockers: tuple[Blocker, ...],
                 tc: TerminalClass) -> tuple[NextAction, ...]:
    if not blockers:
        return (NextAction.NONE_TERMINAL,)
    m = {
        Blocker.CLINICAL_EFFECT: NextAction.RESEARCH_PRIMARY_SOURCE,
        Blocker.BASELINE_RISK: NextAction.RESEARCH_PRIMARY_SOURCE,
        Blocker.COST: NextAction.RESEARCH_PRIMARY_SOURCE,
        Blocker.UTILITY: NextAction.RESEARCH_PRIMARY_SOURCE,
        Blocker.MORTALITY: NextAction.BUILD_ARCHETYPE_PRIMITIVE,
        Blocker.COMPARATOR: NextAction.VALIDATE_COMPARATOR,
        Blocker.ATTRIBUTION: NextAction.VALIDATE_COMPARATOR,
        Blocker.TRANSPORTABILITY: NextAction.TRANSFERABILITY_ASSESSMENT,
        Blocker.UNCERTAINTY: NextAction.RESEARCH_PRIMARY_SOURCE,
        Blocker.DOUBLE_COUNTING: NextAction.RESOLVE_REGISTRY_CONFLICT,
        Blocker.MODEL_IMPLEMENTATION: NextAction.BUILD_ARCHETYPE_PRIMITIVE,
        Blocker.SOURCE_ACCESS: NextAction.RESEARCH_PRIMARY_SOURCE,
        Blocker.GENOMIC_EVIDENCE: NextAction.RESEARCH_PRIMARY_SOURCE,
    }
    acts = [m[b] for b in blockers]
    if tc is TerminalClass.VALIDATED_REFUSAL:
        acts.append(NextAction.TERMINAL_REFUSAL_REVIEW)
    return tuple(dict.fromkeys(acts))


def closure_rows() -> list[ClosureRow]:
    """The 36, generated from the canonical registry."""
    from econ.audit.validation_matrix import rows as canonical

    out: list[ClosureRow] = []
    for r in canonical():
        tc = _terminal_class(_adjudicated_class(
            r["economic_pathway_id"], r["final_validation_status"]))
        blockers = _blockers_for(r, tc)
        dqaly = _estimable(r, "incremental_qalys")
        dcost = _estimable(r, "incremental_cost")
        out.append(ClosureRow(
            finding_id=r["finding_id"], finding=r["finding"],
            gene=r["gene"],
            clinical_pathway_id=r["clinical_pathway_id"],
            economic_pathway_id=r["economic_pathway_id"],
            terminal_class=tc, model_family=_family(r["model_type"]),
            provenance=_provenance(r, tc),
            # No pathway in the portfolio yet has a defensible survival
            # gain. Recorded as False rather than 0.0 -- a modeled zero
            # and an absent estimate are different results.
            delta_ly_estimable=False,
            delta_qaly_estimable=dqaly, delta_cost_estimable=dcost,
            nmb_estimable=_estimable(r, "nmb") and dqaly and dcost,
            blockers=blockers,
            next_actions=_actions_for(blockers, tc),
            refusal_reason=(r.get("limitations") or "")
            if tc is TerminalClass.VALIDATED_REFUSAL else "",
        ))
    return out


@dataclass(frozen=True)
class PortfolioClosureStatus:
    """The release condition, computed rather than asserted."""

    total: int
    terminal: int
    unresolved: int
    by_class: dict[str, int]
    numeric_coverage: int
    rows_with_defects: dict[str, tuple[str, ...]]
    duplicate_economic_pathways: dict[str, int]

    @property
    def counts_reconcile(self) -> bool:
        return sum(self.by_class.values()) == self.total

    #: Portfolio-level invariants that terminal counts do not capture.
    #: Added after the release condition reported READY while a known
    #: architectural defect was open: counting 36 terminal rows says
    #: nothing about whether two dedup ledgers still disagree.
    portfolio_invariants: dict[str, int] = field(default_factory=dict)
    architectural_blockers: tuple[str, ...] = ()

    @property
    def invariants_hold(self) -> bool:
        return all(v == 0 for v in self.portfolio_invariants.values())

    @property
    def economic_aggregation_ready(self) -> bool:
        """Whether ECONOMIC CREDIT AGGREGATION is correct.

        DELIBERATELY NARROWER THAN `release_ready`, because one boolean
        cannot carry both claims and collapsing them is how "D15 PASS"
        becomes "production ready". This one says: every pathway is
        terminally adjudicated, the invariants hold, and no
        aggregation-architecture blocker remains. It says NOTHING about
        defects elsewhere in the system.
        """
        return (self.total == EXPECTED_TOTAL
                and self.terminal == EXPECTED_TOTAL
                and self.unresolved == 0
                and not self.rows_with_defects
                and self.counts_reconcile
                and self.invariants_hold
                and not [b for b in self.architectural_blockers
                         if b.startswith("D15")])

    @property
    def release_ready(self) -> bool:
        return (self.total == EXPECTED_TOTAL
                and self.terminal == EXPECTED_TOTAL
                and self.unresolved == 0
                and not self.rows_with_defects
                and self.counts_reconcile
                and self.invariants_hold
                and not self.architectural_blockers)

    def blockers_to_release(self) -> tuple[str, ...]:
        out: list[str] = []
        if self.total != EXPECTED_TOTAL:
            out.append(f"{self.total} pathways, expected {EXPECTED_TOTAL}")
        if self.terminal != self.total:
            out.append(f"{self.total - self.terminal} non-terminal")
        if self.unresolved:
            out.append(f"{self.unresolved} unresolved")
        if not self.counts_reconcile:
            out.append("class counts do not sum to the total")
        for fid, defects in sorted(self.rows_with_defects.items()):
            out.append(f"{fid}: {'; '.join(defects)}")
        for k, v in sorted(self.portfolio_invariants.items()):
            if v:
                out.append(f"invariant {k}: {v}")
        out.extend(self.architectural_blockers)
        return tuple(out)


def _portfolio_invariants(rows: list[ClosureRow]) -> dict[str, int]:
    """The zero-invariants. Every one must read zero at release."""
    return {
        "rows_missing_aggregation_identity": sum(
            1 for r in rows if not r.has_aggregation_identity),
        "numeric_rows_without_provenance": sum(
            1 for r in rows
            if r.carries_numeric and r.provenance is Provenance.NOT_NUMERIC),
        "nmb_without_components": sum(
            1 for r in rows if r.nmb_estimable
            and not (r.delta_qaly_estimable and r.delta_cost_estimable)),
        "refusals_without_specific_reason": sum(
            1 for r in rows
            if r.terminal_class is TerminalClass.VALIDATED_REFUSAL
            and len(r.refusal_reason) < 40),
        "blockers_without_next_action": sum(
            1 for r in rows if r.blockers and not r.next_actions),
        "unmapped_model_families": 0,
    }


def _architectural_blockers() -> tuple[str, ...]:
    """Defects outside any single row that still block release.

    A portfolio of 36 terminal rows can sit on top of an architecture
    that double-counts. Terminal counts cannot see that, which is why
    these are checked separately rather than folded into a row.
    """
    out: list[str] = []
    try:
        reachable = production_reachable_modules()
        if not reachable:
            out.append(
                "could not trace production reachability: no modules "
                "resolved from the entry point, so the architecture is "
                "UNVERIFIED rather than verified")
            return tuple(out)
        if "econ.qualification.double_counting" not in reachable:
            out.append(
                "D15 AUTHORITY UNREACHABLE: econ.double_counting holds the "
                "canonical credit-attribution authority, and no import "
                "chain reaches it from the production entry point. A "
                "ledger nothing calls does not govern a total. Traced by "
                "import graph, not by searching source text for a name.")
        if "econ.qualification.qualified_surface" in reachable:
            # THE SURFACE MUST ASK THE LEDGER, NOT MERELY IMPORT IT.
            # Reachability proves an import exists; it does not prove the
            # headline consults the authority. Asserted on the call.
            if not _surface_delegates_to_the_ledger():
                out.append(
                    "D15 SURFACE DOES NOT DELEGATE: the headline is not "
                    "produced by the canonical ledger, so it is computed "
                    "by a second authority even though the ledger is "
                    "importable. Established by CALLING the surface with "
                    "the ledger replaced, not by searching source text.")
        out.extend(NON_D15_RELEASE_BLOCKERS)
    except Exception as exc:                        # pragma: no cover
        out.append(f"could not verify the dedup architecture: {exc!r}")
    return tuple(out)


def status() -> PortfolioClosureStatus:
    rows = closure_rows()
    by_class = Counter(r.terminal_class.value for r in rows)
    defects = {r.finding_id: r.defects() for r in rows if r.defects()}
    dupes = {k: v for k, v in
             Counter(r.economic_pathway_id for r in rows).items() if v > 1}
    return PortfolioClosureStatus(
        total=len(rows),
        terminal=sum(1 for r in rows if r.is_terminal),
        unresolved=sum(1 for r in rows if not r.is_terminal),
        by_class=dict(by_class),
        numeric_coverage=sum(1 for r in rows if r.carries_numeric),
        rows_with_defects=defects,
        duplicate_economic_pathways=dupes,
        portfolio_invariants=_portfolio_invariants(rows),
        architectural_blockers=_architectural_blockers())


def audit() -> dict:
    s = status()
    rows = closure_rows()
    return {
        "total": s.total, "terminal": s.terminal,
        "unresolved": s.unresolved,
        "by_terminal_class": s.by_class,
        "numeric_coverage": s.numeric_coverage,
        "by_model_family": dict(Counter(r.model_family.value for r in rows)),
        "lifetime_engine_applicable": sum(
            1 for r in rows if r.model_family.uses_the_lifetime_engine),
        "delta_ly_estimable": sum(1 for r in rows if r.delta_ly_estimable),
        "blocker_frequency": dict(Counter(
            b.value for r in rows for b in r.blockers)),
        "rows_with_defects": s.rows_with_defects,
        "portfolio_invariants": s.portfolio_invariants,
        "architectural_blockers": s.architectural_blockers,
        "release_ready": s.release_ready,
        "blockers_to_release": s.blockers_to_release(),
    }

# ══════════════════════════════════════════════════════════════════════════
# PRODUCTION REACHABILITY, TRACED
#
# WHAT THIS REPLACED, AND WHY IT MATTERED. The architectural check here
# used to read `econ/engine.py` as TEXT and test `"double_counting" in
# live`. That substring is satisfied by `engine.py`'s own unrelated dict
# key of the same name, so the only automated check that the ledger
# governed the engine passed on a NAME COLLISION. It also used a relative
# path, so it silently degraded to an exception message whenever the
# working directory was not the repository root.
#
# A check that can pass for the wrong reason is worse than no check,
# because it converts an open question into a recorded answer.
# ══════════════════════════════════════════════════════════════════════════

#: The one console entry point, per `pyproject.toml [project.scripts]`.
PRODUCTION_ENTRY_POINTS: tuple[str, ...] = ("cli.py",)


def _repo_root():
    import pathlib
    return pathlib.Path(__file__).resolve().parents[2]


def _module_to_path(module: str, root):
    rel = module.replace(".", "/")
    for cand in (root / f"{rel}.py", root / rel / "__init__.py"):
        if cand.is_file():
            return cand
    return None


def _imported_modules(path, package: str) -> set[str]:
    """Module names this file imports, resolved to repo-local names.

    Relative imports are resolved against the importing file's own
    package, because `from . import engine` inside `econ/` means
    `econ.engine` and a name-only scan would miss it entirely -- which
    is how a dedup site can look unreachable while running.
    """
    import ast
    out: set[str] = set()
    try:
        tree = ast.parse(path.read_text(encoding="utf-8"))
    except (SyntaxError, UnicodeDecodeError):       # pragma: no cover
        return out
    parts = package.split(".") if package else []
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for a in node.names:
                out.add(a.name)
        elif isinstance(node, ast.ImportFrom):
            if node.level:
                base = parts[:len(parts) - node.level + 1]
                stem = ".".join(base + ([node.module] if node.module else []))
            else:
                stem = node.module or ""
            if stem:
                out.add(stem)
                # `from pkg import mod` also couples pkg.mod.
                for a in node.names:
                    out.add(f"{stem}.{a.name}")
    return out


def production_reachable_modules() -> frozenset[str]:
    """Repo-local modules reachable by import from a production entry.

    BREADTH-FIRST OVER THE IMPORT GRAPH, including function-local
    imports -- `ast.walk` does not care about nesting, and a
    function-local import is exactly how several economic modules are
    actually coupled.

    Reachability here means IMPORT reachability, which is the weaker of
    the two claims worth making: a module can be imported without any
    of its summation functions being called. So this is used to detect
    the UNREACHABLE case, where the conclusion is sound -- if no import
    chain arrives, no call can either.
    """
    root = _repo_root()
    seen: set[str] = set()
    queue: list[tuple[str, object]] = []
    for entry in PRODUCTION_ENTRY_POINTS:
        path = root / entry
        if path.is_file():
            name = entry[:-3]
            seen.add(name)
            queue.append((name, path))
    while queue:
        name, path = queue.pop()
        package = name.rsplit(".", 1)[0] if "." in name else ""
        if path.name == "__init__.py":
            package = name
        for mod in _imported_modules(path, package):
            if mod in seen:
                continue
            target = _module_to_path(mod, root)
            if target is None:
                continue            # stdlib or third-party
            seen.add(mod)
            queue.append((mod, target))
    return frozenset(seen)

# ══════════════════════════════════════════════════════════════════════════
# NON-D15 RELEASE BLOCKERS
#
# WHY THESE LIVE HERE. Closing D15 removes D15's blocker, and if nothing
# else were recorded `release_ready` would flip to True the moment the
# ledger became authoritative. That would be an over-claim: economic
# credit aggregation being correct is not the same statement as the
# system being releasable, and a single boolean cannot carry both.
#
# Each entry is a finding with a file:line, confirmed by trace, recorded
# in §6.6 of docs/evidence/D15-AGGREGATION-SPEC.md and deliberately NOT
# fixed inside D15 -- absorbing them would have turned a defect closure
# into a portfolio-wide refactor. They are listed so that not fixing
# them is a decision on the record rather than an oversight.
# ══════════════════════════════════════════════════════════════════════════

NON_D15_RELEASE_BLOCKERS: tuple[str, ...] = (
    "MARKOV RENDER BYPASS (severe): build_voi_html (report/pages/economics/voi.py) renders "
    "Markov incremental life-years from the raw voi_result dict, bypassing "
    "report/validate.py:897-909, which exists to block an unqualified "
    "life-year figure. Two consumption paths, one validated.",
    "CONTRADICTORY DEDUP TIE-BREAKS (severe): econ/health_economics.py:3304 "
    "and :4326 are two dedup loops in one file; :4326 keeps the higher "
    "value, which :3210 names as 'precisely how a duplicate wins'.",
    "FABRICATED QALY (severe): econ/value_of_information.py:334 uses "
    "float(f.get('qaly_gain') or 0.5). Being falsiness-based, it also "
    "converts a MEASURED 0.0 into 0.5 -- which is the reachable "
    "production case: econ/health_economics.py:3452-3469 deliberately "
    "sets qaly_gain = 0.0 for a finding with no declared anchor and sets "
    "no not_valued_reason, so voi.py:214 does not filter it. voi.py:344 "
    "then reads `is not None` and stamps qaly_explicit=True, and "
    "voi.py:1713-1717 promotes the fabricated figure to qaly_override, "
    "shadowing the registry anchor on the pooled path too -- so both "
    "aggregation paths are affected, not one. PALB2 is the one "
    "GENE_ANCHORS gene with no _COI_ROUTES needle, which is how the two "
    "classifiers (he:2708 ignores the gene, voi.py:723 consults it "
    "first) disagree and make the case reachable: $5,655.79, 41% of the "
    "finding's reported value. The 'qaly' entry in _REQUIRED_COI_FIELDS "
    "(voi.py:1215) is consequently a DEAD guard -- deleting it breaks "
    "zero tests. Not detectable downstream: "
    "econ/finding_provenance.py:46 resolve_tier takes no QALY argument "
    "at all. Evidence: docs/evidence/BLOCKERS-1-2-6-TRACE.md",
    "PERSONAL SHEET POOLS ON A GENE REGEX (severe): "
    "econ/health_economics.py:4358,4373-4379 sums total_avoided / "
    "total_qaly_value / total_net over items deduplicated by a gene symbol "
    "extracted from prose (econ/engine.py:406-439) with an f'unique:{i}' "
    "list-index fallback. _COI_ROUTES:2634-2636 routes BOTH "
    "'ischemic-stroke' and 'hypertension polygenic' to one CAD anchor, and "
    "this path pools neither -- so two polygenic panels book two averted "
    "events on one cardiovascular system. Renders as economic_analysis.html "
    "and PersonalView.total_health_economic_value.",
    "VOI TOTAL IS A FLAT PER-FINDING SUM (severe): "
    "econ/value_of_information.py:1481 computes total_expost = "
    "sum(r['nmb'] for r in nmb_rows) - test_cost with one row per finding "
    "LABEL and no decision key, reached from the analyze_value_of_information "
    "call (now in pipeline/stages/synthesis.py) and rendered by "
    "build_voi_html (report/pages/economics/voi.py). Two genes on one anchor (BRCA1+PALB2, "
    "two of MLH1/MSH2/MSH6/PMS2, two of LDLR/APOB/PCSK9) are both priced "
    "and both summed: MLH1+MSH2 book $24,179 of averted colorectal cost "
    "against a $120,000 cost-of-illness figure for one colon, claiming "
    "0.475 of a single case averted. The same function pools correctly "
    "at voi.py:1795-1796 via engine.pool_findings, and "
    "engine.py:350-352 publishes double_count_avoided -- the module "
    "computes the magnitude of the discrepancy its headline declines to "
    "apply. voi.py never imports econ/double_counting.py (zero hits), so "
    "the construct prohibition is unenforced rather than violated. "
    "Evidence: docs/evidence/BLOCKERS-1-2-6-TRACE.md",
    "CROSS-MODAL DEDUP UNREACHABLE (severe): econ/cross_modal.py:101 "
    "deduplicate_benefits keys correctly on (benefit_id, arm, beneficiary) "
    "and has no production caller, so one decision reached by two producers "
    "books twice. econ/health_economics.py:3218-3231 states this in its own "
    "comment.",
    "UNQUALIFIED SHEET SHIPS IN THE QUALIFIED MODE (severe): "
    "pipeline.py writes economic_analysis.html and economics.html "
    "carrying the unqualified personal headline regardless of execution "
    "mode. HALF of this blocker is closed and half is not, and the "
    "distinction matters: every artifact writer now passes through "
    "core/artifact_emission.py, which authorizes the DESTINATION, so "
    "there is no longer an ungated write. It does not inspect CONTENT, "
    "so it does not suppress an unqualified figure in the mode built to "
    "suppress unqualified figures. Claiming the privacy boundary closed "
    "this would be the over-claim it was written to prevent.",
    "PERSONAL SHEET POOLS ON A GENE REGEX, SECOND FAILURE MODE (severe): "
    "econ/health_economics.py:4345-4369 wraps both the function-local "
    "engine import AND the vocabulary comprehension in one try whose "
    "handler is `except Exception`, setting _pooling_applied = False. Any "
    "failure there -- including a NameError on one of the eight "
    "economics dicts at he:4352-4355 -- silently disables pooling and the "
    "report prints the HIGHER, un-pooled total. he:2848-2849 has the "
    "identical shape. A failure that makes a number larger must not be "
    "reachable through a handler that logs nothing.",
)

def _surface_delegates_to_the_ledger() -> bool:
    """Whether the headline actually comes FROM the canonical ledger.

    WHY THIS IS A BEHAVIORAL PROBE AND NOT A SOURCE SEARCH. The check
    this replaced read the surface's source and tested whether the
    string "aggregate_results" appeared in it -- which a COMMENT
    naming the function satisfies. That is the same weakness class as
    the `"double_counting" in engine.py` check removed earlier in this
    defect, reintroduced one layer up while fixing it. A check that can
    pass for the wrong reason converts an open question into a recorded
    answer.

    So: substitute the ledger with a function returning a distinctive
    value and ask the surface for a headline. If the surface computes
    its own total, the value does not come back.
    """
    import econ.qualification.double_counting as dc
    from econ.qualification.double_counting import (AggregationRole, DecompositionMode,
                                      EconomicAggregationResult,
                                      EconomicConstruct, EconomicIdentity,
                                      IdentitySource)
    from econ.qualification.economic_result import DimensionStatus, EconomicResultGateway
    from econ.qualification.perspective import Perspective
    from econ.qualification.qualified_surface import QualifiedEconomics

    _SENTINEL = 424242.42
    construct = EconomicConstruct.NET_MONETARY_BENEFIT_QALY_BASED
    req = EconomicResultGateway.required_dimensions("NMB")
    probe_row = EconomicResultGateway.build(
        "NMB", 1.0, "USD",
        dimensions=[DimensionStatus(d, True, "published") for d in req],
        arm="individual_health", benefit_id="benefit:probe",
        economic_identity=EconomicIdentity(
            economic_pathway_id="benefit:probe", intervention_id="probe_i",
            clinical_outcome_id="probe_o", economic_construct=construct,
            aggregation_role=AggregationRole.PRIMARY,
            perspective=Perspective.HEALTHCARE_SECTOR),
        identity_source=IdentitySource.AUTHORITATIVE_MODEL_SPEC)

    real = dc.aggregate_credits
    try:
        dc.aggregate_credits = lambda records, **kw: (
            EconomicAggregationResult(
                subtotals=((construct, _SENTINEL),), contributing=(),
                excluded=(), unresolved=(),
                decomposition=DecompositionMode.PARENTS_AGGREGATE,
                headline_filtered=True))
        return QualifiedEconomics(results=(probe_row,)).total() == _SENTINEL
    finally:
        dc.aggregate_credits = real
